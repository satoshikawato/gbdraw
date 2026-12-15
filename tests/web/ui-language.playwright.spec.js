// The header Language menu (PD-OI-106), with the browser's language set to
// Japanese. Checked here:
// - a first visit shows English; the menu lists each language in itself, with its lang;
// - a choice of 日本語 shows Japanese at once (header, settings index, Generate),
//   sets <html lang>, drops upper-casing and tracking, and is stored; a reload
//   keeps it and its first mounted frames are already Japanese;
// - in ja, zh-Hans and zh-Hant: the Undo and Redo counts, the preview figure
//   (markup, and the computed font and spacing of every text) and the
//   downloaded SVG export equal those of English; so does a saved Session
//   (createdAt and random row ids aside) in ja and zh-Hans; the PDF export measures the figure as
//   English (its staging element inherits lang="en"; checked in ja);
// - English comes back with the same UI text and accessible names;
// - a Generate in ja and in zh-Hans writes the same Source recipe and Exact
//   replay as one in English;
// - in fr (a Latin-script language) and ko: the page language, the shown
//   catalog, the plural form the locale's rules pick (fr: `one` for 0 and 1),
//   the Hangul font stack and line breaking of ko, and, in fr, the same saved
//   Session and Source recipe as English;
// - in th: the shown catalog in the header and the icon rail, the Thai font
//   stack, and the 12 px floor of the session label and the rail names (a rail
//   name may take two lines and stays inside its entry); no visible text under
//   12 px at the start, with a Session and every section and the custom track
//   stack open, in the History list, the Drawing menu, the feature popup and
//   the rail (OV-3669);
// - in every text style (en cased, ja no-caps, th tall-marks): the page's
//   text style, the figure's English stack, and a truncated text cut at its
//   sides only;
// - at 1024x768, 1280x800 and 1440x900, in all 19 languages: every rail name
//   stays inside the rail column (inside its border and padding) and no word of
//   it is split over two lines (ja フィーチャー, fr Disposition), and the footer holds its text without a page
//   scroll, with nothing drawn over it and the settings pane, its Generate
//   bar and the Result pane ending above it (stacked: en, ja; rail: all 19)
//   (OV-1506, OV-1427, OV-1509); the page does not scroll sideways,
//   the header's mode and Session names keep one line (OV-1515), and each
//   footer item stays whole on one line, with spacing between items (OV-1517);
// - in ja at 1280 and 390 px: no Japanese word of the settings pane (every
//   section open, the color rule hint shown) or of the footer is split over
//   two lines (OV-2448);
// - a notice shown before a choice (Session loaded; the Region Annotations panel notice) shows in the chosen
//   language (OV-2796, OV-3674); so do an open feature popup's Details rows and its record rotation section (OV-3676);
// - in all 17 languages, in Circular and Linear (with a feature selected, a color rule, and then a File card's names
//   block): every shown empty field shows its whole hint, judged by app/field-hint.js hintFit (OV-3901), and every
//   shown button keeps its label inside its box (OV-4013; a label that the truncate rule ends with an ellipsis counts
//   by that element's box);
// - in en and ar at 360 px, a choice dialog that names a long name with no break point (58 characters, and a Load
//   repair name at its 200-character bound) keeps its panel, its texts and the page inside the window, and splits
//   no piece of an item that fits its line;
// - storage that throws, or a catalog that fails to load, leaves English.
// - in every language, the "Suggest a translation fix" link beside the menu is
//   named in that language (English where the catalog has no entry), opens a
//   new tab, and links the translation feedback form with only the shown
//   language and the gbdraw version, with the language tag in the issue title
//   (PD-OI-106 scenario revision 5);
//   at 1024, 1280 and 1440 px the header keeps the menu and the link in view;
// Not checked here: PNG and PDF bytes, the shown Run Info text, and the
// diagnostics text.
const { test, expect } = require('@playwright/test');
const { readFileSync } = require('node:fs');
const { join } = require('node:path');
const { pathToFileURL } = require('node:url');
const { evaluateWithRetainedPromise, generateAndWaitForResult, openApp } = require('./helpers/app-lifecycle.cjs');
const { circularFileInput } = require('./helpers/circular-inputs.cjs');
const { offerTab } = require('./helpers/drawing-bar.cjs');

test.use({ actionTimeout: 20_000, locale: 'ja-JP', viewport: { width: 1280, height: 800 } });

const LANGUAGE_KEY = 'gbdraw.ui-language';
const SESSION = 'HmmtDNA_basic_circular.gbdraw';
const CATALOG_ROOT = join(process.cwd(), 'gbdraw/web/js/utils/i18n-catalogs');
const catalogOf = async (tag) => (await import(pathToFileURL(join(CATALOG_ROOT, `${tag}.js`)).href)).default;

const menu = (page) => page.locator('header select[data-ui-language]');
const loadButton = (page) => page.locator('header [data-history-managed][aria-label]').filter({ has: page.locator('.ph-archive-tray') });
const pageLanguage = (page) => page.evaluate(() => document.documentElement.lang);
const stored = (page) => page.evaluate(() => Object.entries(localStorage));
const history = (page) => page.evaluate(() => ({
  undo: window.__GBDRAW_HISTORY__.getUndoCount(),
  redo: window.__GBDRAW_HISTORY__.getRedoCount(),
  undoEnabled: !document.querySelector('header .app-history-actions button').disabled
}));
// The figure as drawn: its markup and the computed style of its text (the
// pane around it may move, so its pixels are not compared).
const figure = async (page) => {
  const svg = page.locator('.result-pane svg[data-gbdraw-composition]').first();
  await expect(svg).toBeVisible();
  return svg.evaluate((root) => ({
    markup: root.outerHTML,
    text: Array.from(root.querySelectorAll('text, tspan'), (element) => {
      const style = getComputedStyle(element);
      return [style.fontFamily, style.fontSize, style.fontWeight, style.letterSpacing, style.textTransform, element.closest('[lang]')?.getAttribute('lang')].join('|');
    })
  }));
};
// The UI text a reader sees and hears: every text node and accessible attribute
// of the app. A notice keeps the language it was shown in (D-16), so it is
// dismissed first.
const uiText = async (page) => {
  const dismiss = page.locator('[data-app-notice] .app-notice-dismiss');
  if (await dismiss.count()) await dismiss.click();
  await expect(page.locator('[data-app-notice]')).toHaveCount(0);
  return page.evaluate(() => {
  const app = document.getElementById('app');
  const attributes = Array.from(app.querySelectorAll('[aria-label], [title], [placeholder], [alt]'), (element) => ['aria-label', 'title', 'placeholder', 'alt']
    .map((name) => element.getAttribute(name) ?? '').join('|'));
  return { text: app.innerText, attributes };
  });
};

// The SVG export as downloaded.
const exportedSvg = async (page, testInfo, name) => {
  const pending = page.waitForEvent('download', { timeout: 120_000 });
  await page.evaluate(() => window.__GBDRAW_APP__.downloadSVG());
  const path = testInfo.outputPath(name);
  await (await pending).saveAs(path);
  return readFileSync(path, 'utf8');
};
// The lang that the PDF export's staging copy of the figure inherits.
const pdfStagingLang = async (page) => {
  await page.evaluate(() => {
    window.__pdfStaging = [];
    window.__pdfObserver = new MutationObserver((records) => records.forEach((record) => record.addedNodes.forEach((node) => {
      if (node.nodeType === 1 && node.querySelector('svg')) window.__pdfStaging.push(node.closest('[lang]')?.getAttribute('lang') ?? null);
    })));
    window.__pdfObserver.observe(document.body, { childList: true });
  });
  const pending = page.waitForEvent('download', { timeout: 120_000 });
  await page.evaluate(() => window.__GBDRAW_APP__.downloadPDF());
  await pending;
  return page.evaluate(() => { window.__pdfObserver.disconnect(); return window.__pdfStaging; });
};
// Generate, then the Run Info's Source recipe and Exact replay.
const generatedRecipes = async (page) => {
  await generateAndWaitForResult(page);
  return page.evaluate(() => {
    const { sourceRecipe, exactReplay } = window.__GBDRAW_APP__.lastRunInfo;
    return JSON.stringify({ sourceRecipe, exactReplay });
  });
};

const loadSession = async (page) => {
  await page.locator('input[accept*=".gbdraw"]').setInputFiles(join(process.cwd(), 'gbdraw/web/gallery/sessions', SESSION));
  await page.waitForFunction(() => !window.__GBDRAW_APP__.sessionImportPending
    && window.__GBDRAW_APP__.results.length > 0, null, { timeout: 180_000 });
};

// Save Session's bytes without its time stamp and random ids. The loaded Session has a
// title, so Save asks for none; a second Save asks whether to download the
// same file again, and its primary action (in any language) does.
const savedSession = async (page, testInfo, name) => {
  const pending = page.waitForEvent('download', { timeout: 120_000 });
  await page.locator('header button[aria-describedby="session-save-help"]').click();
  const again = page.locator('[data-choice-prompt] button.btn-primary[data-choice-prompt-action]');
  const download = await Promise.race([pending, again.waitFor({ timeout: 120_000 }).then(async () => {
    await again.click();
    return pending;
  }, () => pending)]);
  // The pointer leaves the dialog's button, which lies over the Result: a feature under the pointer takes a hover
  // style that the figure comparisons would read.
  await page.mouse.move(0, 0);
  const path = testInfo.outputPath(name);
  await download.saveAs(path);
  const { readSavedSession } = await import(pathToFileURL(join(__dirname, 'helpers/session-documents.mjs')).href);
  const session = await readSavedSession(new Blob([readFileSync(path)]));
  delete session.createdAt;
  // A load makes new random row ids; the zh-Hans save follows a reload.
  return JSON.stringify(session).replace(/[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}/g, '<uuid>');
};

// A file Session Load fits the Result to the preview (R17-25), so the zoom and pan a Save
// writes after a Load follow the preview's size in the language shown at that Load.
const withoutLoadView = (saved) => {
  const session = JSON.parse(saved);
  const drop = (value) => {
    if (Array.isArray(value)) value.forEach(drop);
    else if (value && typeof value === 'object') {
      if (value.ui && typeof value.ui === 'object') {
        delete value.ui.zoom;
        delete value.ui.canvasPan;
      }
      Object.values(value).forEach(drop);
    }
  };
  drop(session);
  return JSON.stringify(session);
};
// The zoom readout beside Fit shows that fitted zoom too.
const withoutLoadZoom = ({ text, attributes }) => ({ text: text.replace(/\n\d+%\nFit\n/, '\n<fitted zoom>\nFit\n'), attributes });

test('a choice shows the UI in that language at once and changes no Result, History, or Session', async ({ page }, testInfo) => {
  test.setTimeout(420_000);
  const [ja, zhHans, zhHant] = await Promise.all(['ja', 'zh-Hans', 'zh-Hant'].map(catalogOf));
  const errors = [];
  page.on('pageerror', (error) => errors.push(String(error)));
  page.on('dialog', (dialog) => dialog.accept());

  // A first visit is English although the browser's language is Japanese.
  await openApp(page);
  expect(await page.evaluate(() => navigator.language)).toBe('ja-JP');
  await expect.poll(() => pageLanguage(page)).toBe('en');
  await expect(menu(page)).toHaveValue('en');
  await expect(menu(page)).toHaveAccessibleName('Language');
  await expect(menu(page).locator('option')).toHaveText([
    'English', 'Bahasa Indonesia', 'Deutsch', 'Español', 'Français', 'Italiano', 'Polski', 'Português', 'Tiếng Việt', 'Türkçe', 'Русский',
    'Українська', 'العربية', 'فارسی', 'ไทย', '日本語', '简体中文', '繁體中文', '한국어'
  ]);
  expect(await menu(page).locator('option').evaluateAll((options) => options.map((option) => option.lang)))
    .toEqual(['en', 'id', 'de', 'es', 'fr', 'it', 'pl', 'pt', 'vi', 'tr', 'ru', 'uk', 'ar', 'fa', 'th', 'ja', 'zh-Hans', 'zh-Hant', 'ko']);
  await expect(loadButton(page)).toHaveAccessibleName('Load Session');
  expect(await stored(page)).toEqual([]);

  await loadSession(page);
  const english = { figure: await figure(page), history: await history(page), ui: await uiText(page) };
  const englishSession = await savedSession(page, testInfo, 'en.gbdraw');
  const englishSvg = await exportedSvg(page, testInfo, 'en.svg');
  expect(englishSvg).toContain('<svg');

  await menu(page).selectOption('ja');
  await expect.poll(() => pageLanguage(page)).toBe('ja');
  await expect(loadButton(page)).toHaveAccessibleName(ja['Load Session']);
  await expect(loadButton(page)).toContainText(ja['Load Session']);
  await expect(menu(page)).toHaveAccessibleName(ja.Language);
  await expect(page.getByRole('navigation', { name: ja['Settings sections'] })
    .getByRole('button', { name: ja['Go to {section}'].replace('{section}', ja.Labels), exact: true })).toBeVisible();
  await expect(page.getByRole('button', { name: ja['Generate Diagram'], exact: true })).toBeVisible();
  // The diagram mode keeps the key 'Linear'; the Record Size Mode option has its own (OV-1387, i18n-catalogs.test.mjs).
  // The Circular Session holds no Linear drawing, so the bar offers Linear (the offer's label is the same key).
  await expect(offerTab(page)).toHaveAccessibleName(ja.Linear);
  // No upper-casing or tracking in Japanese.
  expect(await page.locator('header .app-session-label').evaluate((element) => {
    const style = getComputedStyle(element);
    return [style.textTransform, style.letterSpacing];
  })).toEqual(['none', 'normal']);
  expect(await history(page)).toEqual(english.history);
  expect(await figure(page)).toEqual(english.figure);
  expect(await savedSession(page, testInfo, 'ja.gbdraw')).toBe(englishSession);
  expect(await exportedSvg(page, testInfo, 'ja.svg')).toBe(englishSvg);
  expect(await pdfStagingLang(page)).toEqual(['en']);
  expect(await stored(page)).toEqual([[LANGUAGE_KEY, 'ja']]);

  // A reload keeps Japanese, and the first frame the app paints is already Japanese.
  await page.addInitScript(() => {
    window.__firstNames = [];
    const read = () => {
      // The page holds the template until Vue mounts it (v-cloak).
      const mounted = window.__GBDRAW_APP__ && !document.getElementById('app')?.hasAttribute('v-cloak');
      const button = document.querySelector('header button[aria-describedby="session-save-help"]');
      if (mounted && button) window.__firstNames.push(button.getAttribute('aria-label'));
      if (window.__firstNames.length < 2) requestAnimationFrame(read);
    };
    requestAnimationFrame(read);
  });
  await openApp(page);
  await expect.poll(() => pageLanguage(page)).toBe('ja');
  await expect(menu(page)).toHaveValue('ja');
  expect(await page.evaluate(() => window.__firstNames)).toEqual([ja['Save Session'], ja['Save Session']]);
  await loadSession(page);
  const japanese = await history(page);

  for (const [tag, catalog] of [['zh-Hans', zhHans], ['zh-Hant', zhHant]]) {
    await menu(page).selectOption(tag);
    await expect.poll(() => pageLanguage(page)).toBe(tag);
    await expect(loadButton(page)).toHaveAccessibleName(catalog['Load Session']);
    await expect(page.getByRole('button', { name: catalog['Generate Diagram'], exact: true })).toBeVisible();
    expect(await page.locator('body').evaluate((body) => getComputedStyle(body).fontFamily)).not.toMatch(/^'?Inter'?, "?Noto Sans JP/);
    expect(await history(page)).toEqual(japanese);
    expect(await figure(page)).toEqual(english.figure);
    expect(await exportedSvg(page, testInfo, `${tag}.svg`)).toBe(englishSvg);
    if (tag === 'zh-Hans') {
      expect(withoutLoadView(await savedSession(page, testInfo, `${tag}.gbdraw`))).toBe(withoutLoadView(englishSession));
    }
  }

  // English comes back exactly, but for the zoom the Load after the reload fitted.
  await menu(page).selectOption('en');
  await expect.poll(() => pageLanguage(page)).toBe('en');
  expect(withoutLoadZoom(await uiText(page))).toEqual(withoutLoadZoom(english.ui));
  expect(await figure(page)).toEqual(english.figure);
  expect(await stored(page)).toEqual([[LANGUAGE_KEY, 'en']]);

  // Generate writes the same Source recipe and Exact replay in every language.
  const englishRecipes = await generatedRecipes(page);
  expect(englishRecipes).toContain('gbdraw');
  for (const tag of ['ja', 'zh-Hans']) {
    await menu(page).selectOption(tag);
    await expect.poll(() => pageLanguage(page)).toBe(tag);
    expect(await generatedRecipes(page)).toBe(englishRecipes);
  }
  // OV-1678: the Run info tab shows its notes and the Reproducibility files
  // description in the UI language, while the Run info keeps them in English.
  const zh = await catalogOf('zh-Hans');
  await page.getByRole('button', { name: zh['Run info'], exact: true }).click();
  const panel = page.locator('.run-info-panel');
  const { notes, description } = await page.evaluate(() => window.__GBDRAW_APP__.lastRunInfo)
    .then((info) => ({ notes: info.reproducibility.notes, description: info.downloadBundle.description }));
  // The stored notes are unchanged; the tab shows only the notes a reader acts on (ui-copy-diet 2026-11-02).
  expect(notes).toContain('The Source recipe can be rerun with the uploaded file names shown here.');
  await expect(panel.getByText(zh['The Source recipe can be rerun with the uploaded file names shown here.'], { exact: true })).toHaveCount(0);
  await expect(panel.getByText(zh['Source recipe'], { exact: true })).toBeVisible();
  const shown = await panel.locator('p').allTextContents();
  for (const english of [...notes, description]) expect(shown.map((text) => text.trim())).not.toContain(english);
  await panel.screenshot({ path: testInfo.outputPath('run-info-zh-Hans.png') });
  expect(errors).toEqual([]);
});

// The app's own translation module (one instance per page): the form a count shows.
const recordCounts = (page) => page.evaluate(async () => {
  const { tn } = await import('./js/utils/i18n.js');
  return [0, 1, 2].map((count) => tn(count, '{count} record', '{count} records'));
});

// OV-2796: a notice shown before a language choice shows in the chosen language, as the rest of the page does.
test('a notice shown before a language choice rewords in the chosen language', async ({ page }) => {
  test.setTimeout(300_000);
  const ja = await catalogOf('ja');
  const file = 'hepatoplasmataceae_collinear.gbdraw';
  await page.setViewportSize({ width: 1440, height: 900 });
  await openApp(page);
  await page.locator('input[accept*=".gbdraw"]').setInputFiles(join(process.cwd(), 'gbdraw/web/gallery/sessions', file));
  const noticeText = page.locator('[data-app-notice] p').first();
  await expect(noticeText).toHaveText(`Session loaded: ${file}.`, { timeout: 180_000 });
  await menu(page).selectOption('ja');
  await expect.poll(() => pageLanguage(page)).toBe('ja');
  await expect(noticeText).toHaveText(ja['Session loaded: {file}.'].replace('{file}', file));
});

// OV-3674: the Region Annotations panel notice shown before a language choice shows in the chosen language too.
test('the annotation panel notice shown before a language choice rewords in the chosen language', async ({ page }) => {
  const ja = await catalogOf('ja');
  await page.setViewportSize({ width: 1440, height: 900 });
  await openApp(page);
  const card = page.locator('[data-setting="region-annotations"]');
  await card.locator('summary').first().press('Enter');
  const add = card.getByRole('button', { name: 'Add annotation set', exact: true });
  await add.click();
  await add.click();
  const ids = card.getByLabel('Annotation set id', { exact: true });
  await expect(ids).toHaveCount(2);
  const [used, second] = [await ids.first().inputValue(), await ids.nth(1).inputValue()];
  await ids.nth(1).fill(used);
  await ids.nth(1).dispatchEvent('change');
  const notice = card.locator('p[role="status"][aria-atomic="true"]').first();
  await expect(notice).toHaveText(`Set id "${used}" is used by another set, so it was saved as "${second}".`);
  await menu(page).selectOption('ja');
  await expect.poll(() => pageLanguage(page)).toBe('ja');
  await expect(notice).toHaveText(ja['Set id "{text}" is used by another set, so it was saved as "{stored}".']
    .replace('{text}', used).replace('{stored}', second));
});

// OV-3676: a popup open while the language changes (a keyboard choice in the menu leaves it open) shows its rows,
// choices and preview in the chosen language.
test('an open feature popup rewords its Details rows and record rotation section in the chosen language', async ({ page }) => {
  test.setTimeout(240_000);
  const ja = await catalogOf('ja');
  await openApp(page);
  await circularFileInput(page, 'gb').setInputFiles(join(process.cwd(), 'tests/fixtures/feature_location_search.gb'));
  await generateAndWaitForResult(page);
  await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    await app.openFeatureEditorFromList(app.extractedFeatures.find((feature) => feature.locus_tag === 'LOC_0001'), null);
  });
  const popup = page.locator('.feature-popup');
  await popup.locator('#feature-record-actions-toggle').click();
  const preview = popup.locator('#feature-record-rotation-preview');
  await expect(preview).toHaveText(/^LOCTEST will start at [\d,]+ · orientation unchanged$/);
  const start = (await preview.textContent()).match(/at ([\d,]+)/)[1];
  const startChoice = popup.locator('label').filter({ has: page.locator('input[name="feature-record-rotation-position"][value="start"]') });
  await expect(startChoice).toHaveText('Start of the record');
  await menu(page).selectOption('ja');
  await expect.poll(() => pageLanguage(page)).toBe('ja');
  await expect(preview).toHaveText(`${ja['{record} will start at {start}'].replace('{record}', 'LOCTEST').replace('{start}', start)} · ${ja['orientation unchanged']}`);
  await expect(startChoice).toHaveText(ja['Start of the record']);
  await popup.locator('button').filter({ hasText: new RegExp(`^${ja.Details}$`) }).click();
  await expect(popup.locator('dt').first()).toHaveText(ja['Feature type']);
});

// OV-3676: a match popup opened before a language choice shows its texts in the chosen language: the menu's keyboard
// path leaves the popup open.
test('a match popup opened before a language choice rewords in the chosen language', async ({ page }) => {
  test.setTimeout(300_000);
  const ja = await catalogOf('ja');
  const file = 'hepatoplasmataceae_collinear.gbdraw';
  await page.setViewportSize({ width: 1440, height: 900 });
  await openApp(page);
  await page.locator('input[accept*=".gbdraw"]').setInputFiles(join(process.cwd(), 'gbdraw/web/gallery/sessions', file));
  await expect(page.locator('[data-app-notice] p').first()).toHaveText(`Session loaded: ${file}.`, { timeout: 180_000 });
  const match = page.locator('.shadow-xl.origin-top > svg [data-gbdraw-match-id][data-match-kind="collinear"]').first();
  await match.focus();
  await match.press('Enter');
  await expect(page.getByRole('dialog', { name: 'Pairwise match details' })).toBeVisible();
  // Found by its class: its accessible name is worded too.
  const dialog = page.locator('.pairwise-match-popup');
  const title = dialog.locator('[data-match-popup-title]');
  await expect(title).toHaveText('Collinear block');
  const pairs = dialog.locator('[data-collinear-gene-pairs] > summary');
  const pairsText = (await pairs.innerText()).trim();
  const count = pairsText.match(/^(\d+) gene pairs?$/)?.[1];
  expect(count, pairsText).toBeTruthy();
  await menu(page).selectOption('ja');
  await expect.poll(() => pageLanguage(page)).toBe('ja');
  await expect(page.getByRole('dialog', { name: ja['Pairwise match details'] })).toBeVisible();
  await expect(title).toHaveText(ja['Collinear block']);
  await expect(pairs).toHaveText(ja['{count} gene pairs'].replace('{count}', count));
});

test('French and Korean show their catalogs and plural forms, and French changes no Session or Source recipe', async ({ page }, testInfo) => {
  test.setTimeout(420_000);
  const [fr, ko] = await Promise.all(['fr', 'ko'].map(catalogOf));
  const errors = [];
  page.on('pageerror', (error) => errors.push(String(error)));
  page.on('dialog', (dialog) => dialog.accept());
  await openApp(page);
  await loadSession(page);
  const englishSession = await savedSession(page, testInfo, 'en.gbdraw');
  expect(await recordCounts(page)).toEqual(['0 records', '1 record', '2 records']);

  await menu(page).selectOption('fr');
  await expect.poll(() => pageLanguage(page)).toBe('fr');
  await expect(loadButton(page)).toHaveAccessibleName(fr['Load Session']);
  await expect(page.getByRole('button', { name: fr['Generate Diagram'], exact: true })).toBeVisible();
  // French takes the `one` form for 0 and 1.
  expect(await recordCounts(page)).toEqual([
    fr['{count} record'].replace('{count}', '0'), fr['{count} record'].replace('{count}', '1'), fr['{count} records'].replace('{count}', '2')
  ]);
  expect(await savedSession(page, testInfo, 'fr.gbdraw')).toBe(englishSession);
  // A Generate in French writes the Source recipe and Exact replay of one in English.
  const frenchRecipes = await generatedRecipes(page);
  expect(frenchRecipes).toContain('gbdraw');
  // With the Result in French: the drawer's Legend toolbar stays inside the
  // drawer (OV-1520), and the feature popup's tabs show their whole names, also
  // at phone width (OV-1527).
  const drawer = page.locator('.right-drawer');
  await page.locator('.drawer-toggle').click();
  await drawer.locator('[aria-controls="right-drawer-panel-legend"]').click();
  expect(await drawer.evaluate((panel) => {
    const toolbar = panel.querySelector('[data-legend-tab-toolbar]');
    const right = panel.getBoundingClientRect().right;
    return {
      scrolls: toolbar.scrollWidth > toolbar.clientWidth || panel.scrollWidth > panel.clientWidth,
      past: [...toolbar.children].filter((child) => child.getBoundingClientRect().right > right + 0.5).map((child) => child.textContent.trim())
    };
  })).toEqual({ scrolls: false, past: [] });
  await drawer.locator('[aria-controls="right-drawer-panel-features"]').click();
  await drawer.getByRole('button', { name: fr.Edit, exact: true }).first().click();
  const featurePopup = page.locator('.feature-popup');
  await expect(featurePopup).toBeVisible();
  await page.setViewportSize({ width: 390, height: 844 });
  await expect.poll(() => featurePopup.evaluate((element) => {
    const strip = element.querySelector('button:has(> .ph-list-bullets)').parentElement;
    const box = strip.getBoundingClientRect();
    return [...strip.querySelectorAll('button')].filter((tab) => {
      const name = tab.querySelector('span');
      const rect = tab.getBoundingClientRect();
      return name.scrollWidth > name.clientWidth || rect.left < box.left - 0.5 || rect.right > box.right + 0.5;
    }).map((tab) => tab.textContent.trim());
  })).toEqual([]);
  await page.setViewportSize({ width: 1280, height: 800 });
  await page.getByRole('button', { name: fr['Close feature popup'], exact: true }).click();
  await page.locator('.drawer-toggle').click();
  await menu(page).selectOption('en');
  await expect.poll(() => pageLanguage(page)).toBe('en');
  expect(await generatedRecipes(page)).toBe(frenchRecipes);

  await menu(page).selectOption('ko');
  await expect.poll(() => pageLanguage(page)).toBe('ko');
  await expect(loadButton(page)).toHaveAccessibleName(ko['Load Session']);
  // Korean has one form for every count.
  expect(await recordCounts(page)).toEqual([0, 1, 2].map((count) => ko['{count} records'].replace('{count}', String(count))));
  expect(await page.locator('body').evaluate((body) => {
    const style = getComputedStyle(body);
    return [style.fontFamily.includes('Apple SD Gothic Neo'), style.wordBreak];
  })).toEqual([true, 'keep-all']);
  expect(await page.locator('header .app-session-label').evaluate((element) => {
    const style = getComputedStyle(element);
    return [style.textTransform, style.letterSpacing];
  })).toEqual(['none', 'normal']);
  expect(await stored(page)).toEqual([[LANGUAGE_KEY, 'ko']]);
  expect(errors).toEqual([]);
});

// The visible texts under a size: each element outside the figure that shows a
// text of its own (a text node, a field's value or hint, a select's choice), as
// "tag.class size", once each. It reads the sizes after finishing the running CSS transitions: a field's size moves to
// the floor over the 150 ms transition of .form-input after a language change, and a read inside it saw a size between.
// They are finished, not awaited: with a trace recording, as on a CI retry, they never end.
const textsUnder = (page, floor) => page.evaluate((floor) => {
  document.getAnimations().filter((animation) => animation instanceof CSSTransition).forEach((animation) => animation.finish());
  const field = 'input:not([type=checkbox], [type=radio], [type=range], [type=color], [type=file], [type=hidden]), textarea';
  const ownText = (element) => [...element.childNodes].some((node) => node.nodeType === 3 && node.data.trim())
    || (element.matches(field) && Boolean(element.value || element.placeholder)) || element.matches('select');
  const shown = (element) => element.getClientRects().length > 0 && getComputedStyle(element).visibility !== 'hidden' && !element.closest('.sr-only');
  const under = [...document.querySelectorAll('body *')]
    .filter((element) => !element.closest('svg, script, style, template') && ownText(element) && shown(element))
    .map((element) => [element, parseFloat(getComputedStyle(element).fontSize)])
    .filter(([, size]) => size > 0 && size < floor)
    .map(([element, size]) => `${element.tagName.toLowerCase()}${[...element.classList].map((name) => `.${name}`).join('')} ${size}px`);
  return [...new Set(under)].sort();
}, floor);

test('Thai shows its catalog in the header and the rail, in a Thai font and at 12 px or more', async ({ page }) => {
  const th = await catalogOf('th');
  const errors = [];
  page.on('pageerror', (error) => errors.push(String(error)));
  await openApp(page);
  await menu(page).selectOption('th');
  await expect.poll(() => pageLanguage(page)).toBe('th');
  await expect(loadButton(page)).toHaveAccessibleName(th['Load Session']);
  const session = page.locator('header .app-session-label');
  await expect(session).toHaveText(th.Session);
  expect(await session.evaluate((element) => {
    const style = getComputedStyle(element);
    return [style.fontSize, style.textTransform, style.letterSpacing];
  })).toEqual(['12px', 'none', 'normal']);
  expect(await page.locator('body').evaluate((body) => getComputedStyle(body).fontFamily)).toContain('Leelawadee UI');
  // No visible text under the 12 px floor, at the start and in every state below (OV-3669).
  expect(await textsUnder(page, 12)).toEqual([]);
  // With a Session, every section and the Circular custom track stack open.
  await loadSession(page);
  await page.evaluate(() => document.querySelectorAll('details:not(.action-menu)').forEach((details) => { details.open = true; }));
  await page.locator('[aria-controls="circular-custom-track-slots-panel"]').click();
  await page.locator('[data-setting="track-slots"] label input[type="checkbox"]').first().check();
  expect(await textsUnder(page, 12)).toEqual([]);
  // The Preview's feature search bar (its own rule set 11 px).
  expect(await page.locator('.preview-feature-search').evaluate((bar) => [...bar.querySelectorAll('input, select, button, span')]
    .filter((element) => element.getClientRects().length > 0).map((element) => getComputedStyle(element).fontSize)
    .filter((size) => parseFloat(size) < 12))).toEqual([]);
  // The History list, the Drawing menu and the feature popup.
  await page.locator('[data-history-list-toggle]:visible').click();
  await expect(page.locator('.history-list-row').first()).toBeVisible();
  expect(await textsUnder(page, 12)).toEqual([]);
  await page.keyboard.press('Escape');
  await expect(page.locator('.history-list')).toHaveCount(0);
  await page.locator('.drawing-bar-menu .action-menu-toggle').click();
  await expect(page.locator('.drawing-bar-menu .action-menu-item').first()).toBeVisible();
  expect(await textsUnder(page, 12)).toEqual([]);
  await page.locator('.drawing-bar-menu .action-menu-toggle').click();
  await page.locator('.drawer-toggle').click();
  await page.locator('.right-drawer').getByRole('button', { name: th.Edit, exact: true }).first().click();
  await expect(page.locator('.feature-popup')).toBeVisible();
  expect(await textsUnder(page, 12)).toEqual([]);
  await page.keyboard.press('Escape');

  await page.getByRole('button', { name: th['Collapse settings to icons'], exact: true }).click();
  const font = page.locator('.settings-index nav > button[data-settings-entry="font"]');
  await expect(font.locator('span')).toHaveText(th.Font);
  expect(await font.evaluate((button) => {
    const name = button.querySelector('span');
    const outer = button.getBoundingClientRect();
    const inner = name.getBoundingClientRect();
    return {
      size: getComputedStyle(name).fontSize,
      inside: inner.left >= outer.left - 0.5 && inner.right <= outer.right + 0.5 && inner.top >= outer.top - 0.5 && inner.bottom <= outer.bottom + 0.5
    };
  })).toEqual({ size: '12px', inside: true });
  expect(await textsUnder(page, 12)).toEqual([]);
  expect(errors).toEqual([]);
});

// The definition line Style rows of a Linear drawing (Record Labels), each open: a field's hint (Size, and the fill value
// beside the Color state) and the Color state's word (Auto) each fit inside their box, measured in the box's own font,
// and every field lies inside its Style block. Returns the misfits as "<part> cut <text>" or "<part> outside" (part:
// size, weight, state, fill), once each, and the number of rows.
// A language change can start CSS transitions (Thai's text floor changes the font size of every field); they are
// finished at once, not awaited: with a trace recording, as on a CI retry, they never end and the test timed out.
const definitionStyleFit = (page) => evaluateWithRetainedPromise(page, async () => {
  document.getAnimations().filter((animation) => animation instanceof CSSTransition).forEach((animation) => animation.finish());
  // A field's hint is judged by hintFit of app/field-hint.js, the rule that shows a cut hint's tooltip.
  const { hintFit } = await import(new URL('js/app/field-hint.js', document.baseURI).href);
  // A word of a box: its text's width against the box's width inside its padding and border.
  const overflows = (box) => {
    const style = getComputedStyle(box);
    const range = document.createRange();
    range.selectNodeContents(box);
    const room = box.clientWidth - parseFloat(style.paddingLeft) - parseFloat(style.paddingRight);
    return range.getBoundingClientRect().width > room + 0.5 || box.scrollWidth > box.clientWidth;
  };
  const misfits = [];
  const blocks = [...document.querySelectorAll('details[data-definition-line-style]')].filter((block) => block.getClientRects().length > 0);
  for (const block of blocks) {
    const edge = block.getBoundingClientRect();
    const fields = [...block.querySelectorAll('input:not([type=color]), [data-definition-line-color-state], button')].filter((element) => element.getClientRects().length > 0);
    for (const field of fields) {
      const part = field.matches('input[type=number]') ? 'size' : field.matches('input') ? 'fill' : field.matches('button') ? 'weight' : 'state';
      const box = field.getBoundingClientRect();
      if (box.left < edge.left - 0.5 || box.right > edge.right + 0.5) misfits.push(`${part} outside`);
      const text = field.matches('input') ? field.placeholder : field.textContent.trim();
      if (text && (field.matches('input') ? hintFit(field)?.cut === true : overflows(field))) misfits.push(`${part} cut ${text}`);
    }
  }
  return { rows: blocks.length, misfits: [...new Set(misfits)] };
});

// In every UI language, a Linear definition line's Style row holds its words: the Size hint, the Color state and the
// fill hint each fit their box and stay inside the Style block; the row wraps where it does not fit (OV-3900).
test('a Linear definition line Style row holds its hints and Color state in every language', async ({ page }) => {
  const errors = [];
  page.on('pageerror', (error) => errors.push(String(error)));
  await openApp(page);
  await offerTab(page).click();
  await page.waitForFunction(() => window.__GBDRAW_APP__.mode === 'linear');
  await page.evaluate(() => document.querySelectorAll('details[data-definition-line-style]').forEach((block) => {
    for (let details = block; details; details = details.parentElement?.closest('details')) details.open = true;
  }));
  const misfits = {};
  for (const tag of ['en', 'ja', 'zh-Hans', 'zh-Hant', 'ko', 'es', 'fr', 'pt', 'id', 'vi', 'th', 'de', 'it', 'pl', 'tr', 'ru', 'uk']) {
    await menu(page).selectOption(tag);
    await expect.poll(() => pageLanguage(page)).toBe(tag);
    const fit = await definitionStyleFit(page);
    expect(fit.rows, tag).toBeGreaterThan(0);
    if (fit.misfits.length) misfits[tag] = fit.misfits;
  }
  expect(misfits).toEqual({});
  // A hint wider than its field (a field made narrow, as a narrow pane can) ends with an ellipsis. While the hint is
  // shown and the field is under the pointer or holds the focus, the house tooltip shows it whole (app/field-hint.js);
  // the field gets no title. Soft checks, so a run on a base without the tooltip lists every miss.
  await menu(page).selectOption('de');
  await expect.poll(() => pageLanguage(page)).toBe('de');
  const size = page.locator('details[data-definition-line-style] input[type="number"]').first();
  const tip = page.locator('.ui-tooltip[role="tooltip"]');
  await size.evaluate((field) => { field.previousElementSibling.style.display = 'none'; field.parentElement.style.width = '2rem'; });
  expect(await size.evaluate((field) => getComputedStyle(field).textOverflow)).toBe('ellipsis');
  await size.hover();
  await expect.soft(tip, 'the pointer on the cut field shows its whole hint').toHaveText('Standard');
  await expect.soft(size, 'the field has no title').not.toHaveAttribute('title');
  const [field, shown] = [await size.boundingBox(), (await tip.count()) ? await tip.boundingBox() : null];
  expect.soft(shown && field && (shown.y + shown.height <= field.y || shown.y >= field.y + field.height), 'the tooltip sits above or below the field').toBe(true);
  expect.soft(shown && field && shown.x < field.x + field.width && shown.x + shown.width > field.x, 'the tooltip spans the field, not a control beside it').toBe(true);
  await size.focus();
  await page.keyboard.type('1');
  await expect.soft(tip, 'OV-3902: a value typed with the pointer resting hides the tooltip').toHaveCount(0);
  await expect.soft(size, 'OV-3902: a field holding a value has no hint title').not.toHaveAttribute('title');
  await page.keyboard.press('Backspace');
  await expect.soft(tip, 'OV-3902: clearing the value shows it again without a pointer move').toHaveText('Standard');
  await page.keyboard.type('-');
  await expect.soft(tip, "OV-3902: a number field holding '-' shows no hint, so no tooltip").toHaveCount(0);
  await expect.soft(size, "OV-3902: a number field holding '-' has no hint title").not.toHaveAttribute('title');
  await page.keyboard.press('Backspace');
  await size.evaluate((input) => input.blur());
  await page.mouse.move(0, 0);
  await expect.soft(tip, 'neither pointed at nor focused: no tooltip').toHaveCount(0);
  await size.focus();
  await expect.soft(tip, 'OV-3903: keyboard focus on the cut field shows its whole hint').toHaveText('Standard');
  await page.keyboard.press('Escape');
  await expect.soft(tip, 'Escape hides the tooltip').toHaveCount(0);
  // With the pointer resting on the cut field and the focus in the History list, one Escape closes the list and hides
  // the tooltip.
  await size.evaluate((input) => input.blur());
  await size.hover();
  await expect.soft(tip, 'the pointer on the cut field shows its whole hint again').toHaveText('Standard');
  await page.locator('[data-history-list-toggle]:visible').first().focus();
  await page.keyboard.press('Enter');
  const historyList = page.locator('.history-list');
  await expect(historyList).toBeVisible();
  await page.keyboard.press('Escape');
  await expect.soft(historyList, 'an Escape pressed outside the cut field closes the History list').toHaveCount(0);
  await expect.soft(tip, 'and hides the tooltip').toHaveCount(0);
  await size.evaluate((input) => { input.previousElementSibling.style.display = ''; input.parentElement.style.width = ''; input.blur(); });
  await size.hover();
  await size.focus();
  await expect.soft(tip, 'a field that fits its hint shows no tooltip').toHaveCount(0);
  expect(errors).toEqual([]);
});

// The shown empty fields whose hint is cut, each as "<field>: "<hint>" needs <n> px, room <n> px", after every section
// and File card is opened. The judge is hintFit of app/field-hint.js, imported from the page (the module instance the
// app runs): the rule that shows a cut hint's tooltip, with the measured spin and clear-button room.
const cutHints = (page) => evaluateWithRetainedPromise(page, async () => {
  document.querySelectorAll('details:not(.action-menu), [data-linear-source-fold]').forEach((details) => { details.open = true; });
  await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
  document.getAnimations().filter((animation) => animation instanceof CSSTransition).forEach((animation) => animation.finish());
  const { hintFit } = await import(new URL('js/app/field-hint.js', document.baseURI).href);
  return [...document.querySelectorAll('input[placeholder]')].flatMap((field) => {
    const fit = field.closest('svg') ? null : hintFit(field);
    return fit?.cut ? [`${field.getAttribute('aria-label') || field.placeholder}: "${field.placeholder}" needs ${fit.hint.toFixed(1)} px, room ${fit.room.toFixed(1)} px`] : [];
  });
});

// The shown fields whose hidden hint copy (the [data-hint-width] cell beside it in its .hint-width-field, which sets the
// field's least width) has another font size than the field: such a field is sized for a hint it does not show, too
// wide or too narrow (OV-4419: the Preview selection toolbar's 11 px field took a 12 px copy, and Apply left its line).
const hintCopyFonts = (page) => page.evaluate(() => [...document.querySelectorAll('.hint-width-field > [data-hint-width]')]
  .flatMap((copy) => {
    const field = copy.parentElement.querySelector(':scope > input');
    if (!field || field.getClientRects().length === 0) return [];
    const [copySize, fieldSize] = [copy, field].map((element) => getComputedStyle(element).fontSize);
    return copySize === fieldSize ? [] : [`${field.getAttribute('aria-label') || field.placeholder}: hint copy ${copySize}, field ${fieldSize}`];
  }));

// The misses of the Preview selection toolbar's Legend name row (swatch, name field, Apply), each as "<what>: <widths>".
// The field shows its whole hint (hintFit). Apply stays on the field's line whenever swatch, the field at its hint's
// width (hintFit's hint plus the field's borders, padding and buttons) and Apply fit the row with its gaps; where they
// do not, Apply goes to the line's end below (the Owner's rule for this field, 2026-12-11: the field takes its hint's
// width, the row wraps where needed). Scrolled into the toolbar's view (the toolbar scrolls inside itself, OV-1098),
// Apply is the element at its centre (OV-4419).
const legendNameRow = (page) => evaluateWithRetainedPromise(page, async () => {
  await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
  const { hintFit } = await import(new URL('js/app/field-hint.js', document.baseURI).href);
  const field = document.querySelector('.feature-selection-toolbar .hint-width-field > input');
  if (!(field instanceof HTMLInputElement)) return ['no Legend name field in the selection toolbar'];
  const row = field.parentElement.parentElement;
  const [swatch, apply] = [row.querySelector(':scope > input[type="color"]'), row.querySelector(':scope > button')];
  const fit = hintFit(field);
  if (!fit) return ['the Legend name field shows no hint'];
  const misses = fit.cut ? [`hint "${field.placeholder}" needs ${fit.hint.toFixed(1)} px, room ${fit.room.toFixed(1)} px`] : [];
  const width = (element) => element.getBoundingClientRect().width;
  const gap = parseFloat(getComputedStyle(row).columnGap);
  const need = width(swatch) + gap + (field.offsetWidth - fit.room + fit.hint) + gap + width(apply);
  const [line, at] = [field.getBoundingClientRect(), apply.getBoundingClientRect()];
  if (need <= width(row) && (at.top >= line.bottom || at.bottom <= line.top)) {
    misses.push(`Apply left the field's line: the line needs ${need.toFixed(1)} px, the row has ${width(row).toFixed(1)} px`);
  }
  apply.scrollIntoView({ block: 'nearest' });
  const box = apply.getBoundingClientRect();
  const hit = document.elementFromPoint(box.left + box.width / 2, box.top + box.height / 2);
  if (!hit || !apply.contains(hit)) misses.push(`Apply is not hit at its centre once scrolled into view (${hit ? hit.tagName : 'nothing'} is)`);
  return misses;
});

// The shown buttons whose label is wider than the button's content box (its width less borders and padding), each as
// "<label> (<name>) spills <n> px". The label is the text and icons the button holds; a text cut by the shared
// `truncate` rule (overflow hidden, ending with an ellipsis) is drawn inside its own box, so that box counts (OV-4013).
const spilledLabels = (page) => page.evaluate(() => {
  const clipsWithEllipsis = (style) => style.textOverflow === 'ellipsis' && style.overflowX !== 'visible';
  const extent = (node) => {
    if (node.nodeType === Node.TEXT_NODE) {
      if (!node.data.trim()) return [];
      const range = document.createRange();
      range.selectNodeContents(node);
      return [range.getBoundingClientRect()];
    }
    if (!(node instanceof Element)) return [];
    const style = getComputedStyle(node);
    if (style.display === 'none') return [];
    const box = node.getBoundingClientRect();
    return clipsWithEllipsis(style) ? [box] : [box, ...[...node.childNodes].flatMap(extent)];
  };
  return [...document.querySelectorAll('button, [role="button"]')].flatMap((button) => {
    if (button.closest('svg') || !button.checkVisibility({ checkOpacity: true, checkVisibilityCSS: true })) return [];
    const style = getComputedStyle(button);
    const rects = clipsWithEllipsis(style) ? [] : [...button.childNodes].flatMap(extent).filter((rect) => rect.width > 0);
    if (!rects.length) return [];
    const left = button.getBoundingClientRect().left + button.clientLeft + parseFloat(style.paddingLeft);
    const right = left + button.clientWidth - parseFloat(style.paddingLeft) - parseFloat(style.paddingRight);
    const spill = Math.max(0, left - Math.min(...rects.map((rect) => rect.left)))
      + Math.max(0, Math.max(...rects.map((rect) => rect.right)) - right);
    return spill > 0.5 ? [`"${button.textContent.trim()}" (${button.getAttribute('aria-label') || button.title}) spills ${spill.toFixed(1)} px`] : [];
  });
});

// In every UI language, every shown empty field shows its whole hint and every shown button keeps its label inside its
// box (a label that the truncate rule ends with an ellipsis counts by that element's box), in
// Circular (a new drawing) and in Linear (a Gallery Session, its Preview feature search toolbar shown, with one feature
// selected and the selection's Legend name cleared, and one color rule, whose row adds a Legend name field; the app's
// Python checks a new rule's pattern, so the rule is added once the Session has loaded), then with the File card's
// names block shown (a File-level Organism set). A miss names the language, mode, field or button, and the hint's need
// and room or the label's spill (OV-3901, OV-4010, OV-4013); every shown field's hint copy takes the field's font size
// (OV-4419).
test('every shown empty field shows its whole hint, and every shown button keeps its label inside its box, in every language, in Circular and Linear', async ({ page }) => {
  test.setTimeout(240_000);
  await openApp(page);
  const tags = await menu(page).locator('option').evaluateAll((options) => options.map((option) => option.value));
  expect(tags).toHaveLength(19);
  const cut = [];
  const count = async (mode) => {
    for (const tag of tags) {
      await menu(page).selectOption(tag);
      await expect.poll(() => pageLanguage(page)).toBe(tag);
      cut.push(...[...await cutHints(page), ...await hintCopyFonts(page), ...await spilledLabels(page)].map((miss) => `${tag} ${mode} ${miss}`));
    }
    await menu(page).selectOption('en');
    await expect.poll(() => pageLanguage(page)).toBe('en');
  };
  await count('Circular');
  await page.locator('input[accept*=".gbdraw"]').setInputFiles(join(process.cwd(), 'gbdraw/web/gallery/sessions/lambda_basic_linear.gbdraw'));
  await page.waitForFunction(() => !window.__GBDRAW_APP__.sessionImportPending && window.__GBDRAW_APP__.results.length > 0
    && window.__GBDRAW_APP__.mode === 'linear', null, { timeout: 180_000 });
  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const id = app.extractedFeatures.map((feature) => String(feature?.svg_id || '')).find(Boolean);
    app.selectedFeatureIds = new Set([id]);
    app.selectedFeatureAnchorId = id;
  });
  await page.getByLabel('Selected feature legend name', { exact: true }).fill('');
  await cutHints(page);
  // The Legend name row of the selection toolbar at a phone's width and at a desktop's, in every language; the menu is
  // set at the desktop width (OV-4419).
  const viewport = page.viewportSize();
  for (const [width, height] of [[360, 640], [1280, 800]]) {
    for (const tag of tags) {
      await page.setViewportSize({ width: 1280, height: 800 });
      await menu(page).selectOption(tag);
      await expect.poll(() => pageLanguage(page)).toBe(tag);
      await page.setViewportSize({ width, height });
      cut.push(...(await legendNameRow(page)).map((miss) => `${tag} Linear ${width}x${height} Legend name row: ${miss}`));
    }
  }
  await page.setViewportSize(viewport);
  await menu(page).selectOption('en');
  await expect.poll(() => pageLanguage(page)).toBe('en');
  await page.getByLabel('Qualifier name', { exact: true }).fill('product');
  await page.getByLabel('New color rule pattern', { exact: true }).fill('xyz');
  await page.getByRole('button', { name: 'Add color rule', exact: true }).click();
  await expect(page.getByLabel(/^Color rule \d+ legend name$/).last()).toHaveValue('', { timeout: 60_000 });
  await count('Linear');
  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.setLinearSourceDefaultDefinition(app.linearSourceGroups[0], 'x');
  });
  await expect(page.getByLabel('Subtitle / title for file 1', { exact: true })).toBeVisible();
  await count('Linear File names');
  expect(cut).toEqual([]);
});

// Each locale row names its text style (UI_LOCALES textStyle), and the page
// carries it as data-ui-text-style; the figure keeps the English stack in every
// style. A one-line text that ends with an ellipsis is cut at its sides only, so
// no mark above or below the line is cut (English draws the same pixels).
test('every text style keeps the figure in English type, and a truncated text is cut at its sides only', async ({ page }) => {
  const errors = [];
  page.on('pageerror', (error) => errors.push(String(error)));
  await openApp(page);
  // The Session label takes the shared `truncate` rule, as the History list and a record name do.
  const truncated = page.locator('header .app-session-label');
  const clipOf = () => truncated.evaluate((element) => {
    const style = getComputedStyle(element);
    return [style.overflowX, style.overflowY, style.textOverflow, style.minWidth];
  });
  for (const [tag, textStyle] of [['en', 'cased'], ['ja', 'no-caps'], ['ar', 'tall-marks'], ['fa', 'tall-marks'], ['th', 'tall-marks'], ['en', 'cased']]) {
    await menu(page).selectOption(tag);
    await expect.poll(() => pageLanguage(page)).toBe(tag);
    expect(await page.evaluate(() => document.documentElement.dataset.uiTextStyle)).toBe(textStyle);
    expect(await page.evaluate(() => [...document.querySelectorAll('svg')].map((svg) => getComputedStyle(svg).fontFamily)
      .every((family) => family.startsWith('Inter')))).toBe(true);
    expect(await clipOf()).toEqual(['clip', 'visible', 'ellipsis', '0px']);
  }
  expect(errors).toEqual([]);
});

// Arabic and Persian share Thai's text style: a system font of their script, no
// upper-casing, and the 12 px floor.
test('Arabic and Persian take their script font and the 12 px floor', async ({ page }) => {
  const errors = [];
  page.on('pageerror', (error) => errors.push(String(error)));
  await openApp(page);
  for (const tag of ['ar', 'fa']) {
    await menu(page).selectOption(tag);
    await expect.poll(() => pageLanguage(page)).toBe(tag);
    const body = await page.locator('body').evaluate((element) => getComputedStyle(element).fontFamily);
    expect(body).toContain('Noto Sans Arabic');
    expect(await page.locator('header .app-session-label').evaluate((element) => {
      const style = getComputedStyle(element);
      return [style.fontSize, style.textTransform, style.letterSpacing];
    })).toEqual(['12px', 'none', 'normal']);
  }
  expect(errors).toEqual([]);
});

// The choice dialog at a phone width (360 px): its panel, every text of it (its option buttons included) and the page
// stay inside the window, so a name with no break point (a file or drawing name, a Load repair name at its 200-character
// bound, an annotation set id in an option) breaks inside itself only as a last resort; each piece of an item or an
// option between spaces and the item's `<wbr>` points (OV-3761) that fits its line is not split over two lines.
const choiceDialogFit = (page) => page.evaluate(() => {
  const panel = document.querySelector('[data-choice-prompt] [role="dialog"]');
  const box = panel.getBoundingClientRect();
  const outside = [...panel.querySelectorAll('h2, p, li, li > span, .choice-option, .choice-option span')].filter((element) => {
    const rect = element.getBoundingClientRect();
    return element.scrollWidth > element.clientWidth + 1 || rect.left < box.left - 0.5 || rect.right > box.right + 0.5;
  }).map((element) => `${element.tagName} ${element.textContent.slice(0, 40)}`);
  const canvas = document.createElement('canvas').getContext('2d');
  const split = [];
  for (const item of panel.querySelectorAll('ul:not([data-choice-prompt-lines]) > li, .choice-option span.block')) {
    canvas.font = getComputedStyle(item).font;
    for (const node of item.childNodes) {
      if (node.nodeType !== Node.TEXT_NODE) continue;
      for (const piece of node.data.matchAll(/\S+/g)) {
        if (canvas.measureText(piece[0]).width > item.clientWidth) continue;
        const range = document.createRange();
        range.setStart(node, piece.index);
        range.setEnd(node, piece.index + piece[0].length);
        const tops = new Set([...range.getClientRects()].filter((rect) => rect.width > 0).map((rect) => Math.round(rect.top)));
        if (tops.size > 1) split.push(piece[0]);
      }
    }
  }
  return {
    panel: [Math.round(box.left), Math.round(box.right), panel.scrollWidth <= panel.clientWidth],
    page: document.documentElement.scrollWidth <= document.documentElement.clientWidth,
    window: window.innerWidth,
    outside,
    split
  };
});

test('a choice dialog that names a long name with no break point fits a phone screen in English and Arabic', async ({ page }) => {
  const ar = await catalogOf('ar');
  await openApp(page);
  const name = 'Vibrio_parahaemolyticus_RIMD2210633_chromosome_1_complete';
  const bound = `${'n'.repeat(199)}…`;
  const path = 'drawings[0].renderRequest.layout.multiRecordPositions[0]';
  expect([name.length, bound.length]).toEqual([57, 200]);
  const fits = {};
  for (const tag of ['en', 'ar']) {
    await page.setViewportSize({ width: 1280, height: 800 });
    await menu(page).selectOption(tag);
    await expect.poll(() => pageLanguage(page)).toBe(tag);
    await page.setViewportSize({ width: 360, height: 760 });
    // An option names an annotation set as the Annotations row's choice does ('Draw {set} again', track-slot-edits.js).
    const words = (key) => (tag === 'ar' ? ar[key] : key).replaceAll('{set}', name);
    const option = { id: 'again', label: words('Draw {set} again'), detail: words('A second row draws {set}; the figure shows it twice.'), icon: 'ph-copy' };
    await page.evaluate(({ name, bound, path, option }) => {
      Object.assign(window.__GBDRAW_APP__.choicePrompt, {
        title: `Delete ${name}?`,
        description: `${name} is also used in ${name}.`,
        lines: [{ icon: 'ph-warning', text: `${name} ${name}` }],
        items: [`Saved diagram: the settings (${path}) of sample.gb could not be read.`, `files (${name}, a.gb)`, `files (${bound})`],
        breakPaths: [path, name, bound],
        note: `The font ${name} is kept.`,
        actions: [option, { id: 'ok', label: 'OK', tone: 'primary' }],
        cancelLabel: 'Cancel',
        show: true
      });
    }, { name, bound, path, option });
    const dialog = page.locator('[data-choice-prompt] [role="dialog"]');
    await expect(dialog).toBeVisible();
    expect(await page.evaluate(() => document.documentElement.dir)).toBe(tag === 'ar' ? 'rtl' : 'ltr');
    const fit = await choiceDialogFit(page);
    fits[tag] = { inWindow: fit.panel[0] >= 0 && fit.panel[1] <= fit.window, panel: fit.panel[2], page: fit.page,
      outside: fit.outside, split: fit.split };
    await page.keyboard.press('Escape');
    await expect(dialog).toHaveCount(0);
  }
  const fitting = { inWindow: true, panel: true, page: true, outside: [], split: [] };
  expect(fits).toEqual({ en: fitting, ar: fitting });
});

// A choice dialog taller than the window (OV-4404): its overlay scrolls, so the panel starts at the top with its title
// in the window and its last button is reached by scrolling; a short dialog stays centred between the top and bottom.
const choiceDialogPlace = (page) => page.evaluate(() => {
  const overlay = document.querySelector('[data-choice-prompt]');
  const panel = overlay.querySelector('[role="dialog"]');
  const title = panel.querySelector('h2').getBoundingClientRect();
  const box = panel.getBoundingClientRect();
  overlay.scrollTop = overlay.scrollHeight;
  const buttons = [...panel.querySelectorAll('button')].map((button) => button.getBoundingClientRect());
  const place = {
    titleTop: Math.round(title.top),
    centred: Math.abs(box.top - (window.innerHeight - box.bottom)) <= 1,
    scrolls: overlay.scrollHeight > overlay.clientHeight,
    buttonsReached: buttons.every((rect) => rect.top >= 0 && rect.bottom <= window.innerHeight + 0.5)
  };
  overlay.scrollTop = 0;
  return place;
});

test('a choice dialog taller than a phone screen starts at its title and scrolls to its buttons; a short one stays centred', async ({ page }) => {
  await openApp(page);
  const places = {};
  for (const tag of ['en', 'ar']) {
    await page.setViewportSize({ width: 1280, height: 800 });
    await menu(page).selectOption(tag);
    await expect.poll(() => pageLanguage(page)).toBe(tag);
    await page.setViewportSize({ width: 360, height: 640 });
    for (const size of ['tall', 'short']) {
      await page.evaluate((tall) => {
        Object.assign(window.__GBDRAW_APP__.choicePrompt, {
          title: 'Saved diagram could not be read',
          description: 'Some settings of this Session could not be read.',
          lines: [],
          items: tall ? Array.from({ length: 30 }, (_, index) => `Setting ${index + 1} of sample.gb could not be read.`) : [],
          breakPaths: [],
          note: '',
          actions: [
            { id: 'keep', label: 'Keep the readable settings', detail: 'The others take their defaults.', icon: 'ph-check', tone: 'primary' },
            { id: 'stop', label: 'Do not load', detail: 'The current diagram stays as it is.', icon: 'ph-x' }
          ],
          cancelLabel: 'Cancel',
          show: true
        });
      }, size === 'tall');
      const dialog = page.locator('[data-choice-prompt] [role="dialog"]');
      await expect(dialog).toBeVisible();
      const place = await choiceDialogPlace(page);
      places[`${tag} ${size}`] = size === 'tall'
        ? { titleInWindow: place.titleTop >= 0, scrolls: place.scrolls, buttonsReached: place.buttonsReached }
        : { centred: place.centred, scrolls: place.scrolls };
      await page.keyboard.press('Escape');
      await expect(dialog).toHaveCount(0);
    }
  }
  const tall = { titleInWindow: true, scrolls: true, buttonsReached: true };
  const short = { centred: true, scrolls: false };
  expect(places).toEqual({ 'en tall': tall, 'en short': short, 'ar tall': tall, 'ar short': short });
});

// A user's name in a sentence (OV-4417): the File removal question 'Remove {name}?' at a phone width moves a file
// name that fits a line to the next line whole; break-all split it after 'Remove' ('إزالة' in Arabic). The name is
// long enough that the question wraps in both languages and short enough to fit one line; the case counts the
// line boxes of the whole question and of the name in it.
test('the File removal question keeps a file name that fits its line whole, in English and Arabic', async ({ page }) => {
  const name = 'Vibrio_harveyi_3384_c1.gb';
  await openApp(page);
  await circularFileInput(page, 'gb').setInputFiles({ name, mimeType: 'text/plain',
    buffer: readFileSync(join(process.cwd(), 'tests/fixtures/feature_location_search.gb')) });
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularFileCards.cards.value.length)).toBe(1);
  const result = {};
  for (const tag of ['en', 'ar']) {
    await page.setViewportSize({ width: 1280, height: 800 });
    await menu(page).selectOption(tag);
    await expect.poll(() => pageLanguage(page)).toBe(tag);
    await page.setViewportSize({ width: 360, height: 640 });
    await page.evaluate(() => {
      const cards = window.__GBDRAW_APP__.circularFileCards;
      cards.requestRemoval(cards.cards.value[0].uid);
    });
    const title = page.locator('#circular-source-removal-title');
    await expect(title).toBeVisible();
    result[tag] = await title.evaluate((element, name) => {
      const lineHeight = parseFloat(getComputedStyle(element).lineHeight);
      // The line boxes a range lies on: its rects grouped by their tops, a new line
      // where a top lies over half a line below the previous one.
      const lineCount = (range) => [...range.getClientRects()].filter((rect) => rect.width > 0).map((rect) => rect.top)
        .sort((a, b) => a - b).filter((top, index, tops) => index === 0 || top - tops[index - 1] > lineHeight / 2).length;
      const node = document.createTreeWalker(element, NodeFilter.SHOW_TEXT).nextNode();
      const whole = document.createRange();
      whole.selectNodeContents(element);
      const at = node.data.indexOf(name);
      const named = document.createRange();
      named.setStart(node, at);
      named.setEnd(node, at + name.length);
      const canvas = document.createElement('canvas').getContext('2d');
      canvas.font = getComputedStyle(element).font;
      return { nameFitsLine: canvas.measureText(name).width <= element.clientWidth, titleWraps: lineCount(whole) >= 2,
        nameLines: lineCount(named) };
    }, name);
    await page.keyboard.press('Escape');
    await expect(title).toHaveCount(0);
  }
  const whole = { nameFitsLine: true, titleWraps: true, nameLines: 1 };
  expect(result).toEqual({ en: whole, ar: whole });
});

// The text of a rail name, as line boxes, against the rail column inside its
// border and padding, and each word of it (the words of the page language)
// against the lines it lies on; the footer's text lines against what is drawn
// over them, the bottoms of the settings pane, its Generate bar and the Result
// pane against the footer's top, and the page height against the window.
const railAndFooterFit = (page) => page.evaluate(() => {
  const names = [...document.querySelectorAll('.settings-index nav > button > span')].filter((span) => span.offsetParent);
  const outside = names.flatMap((span) => {
    const column = span.closest('.settings-index');
    const box = column.getBoundingClientRect();
    const style = getComputedStyle(column);
    const range = document.createRange();
    range.selectNodeContents(span);
    const lines = [...range.getClientRects()].filter((rect) => rect.width > 0);
    const left = Math.min(...lines.map((rect) => rect.left));
    const right = Math.max(...lines.map((rect) => rect.right));
    const innerLeft = box.left + parseFloat(style.borderLeftWidth) + parseFloat(style.paddingLeft);
    const innerRight = box.right - parseFloat(style.borderRightWidth) - parseFloat(style.paddingRight);
    return left < innerLeft - 0.5 || right > innerRight + 0.5 ? [span.textContent.trim()] : [];
  });
  const words = new Intl.Segmenter(document.documentElement.lang, { granularity: 'word' });
  const splitWords = names.flatMap((span) => {
    const text = span.firstChild;
    const range = document.createRange();
    const lineTop = (index) => {
      range.setStart(text, index);
      range.setEnd(text, index + 1);
      return [...range.getClientRects()].find((rect) => rect.width > 0)?.top;
    };
    return [...words.segment(text.textContent)].filter((word) => word.isWordLike).flatMap((word) => {
      const tops = [...word.segment].map((_, offset) => lineTop(word.index + offset)).filter((top) => top !== undefined);
      return tops.some((top) => Math.abs(top - tops[0]) > 3) ? [word.segment] : [];
    });
  });
  const footer = document.querySelector('[data-app-footer]');
  const box = footer.getBoundingClientRect();
  const content = [...footer.children].map((child) => child.getBoundingClientRect());
  const coveredLines = [...footer.querySelectorAll(':scope > span')].flatMap((span) => {
    const range = document.createRange();
    range.selectNodeContents(span);
    return [...range.getClientRects()].filter((rect) => rect.width > 1).flatMap((rect) => {
      const hit = document.elementFromPoint(rect.left + rect.width / 2, rect.top + rect.height / 2);
      return hit && footer.contains(hit) ? [] : [String(hit?.className || hit?.tagName || 'nothing').split(' ')[0]];
    });
  });
  const below = ['.settings-pane', '.generate-bar', '.result-pane'].filter((selector) => {
    const element = document.querySelector(selector);
    // A fixed element (the Generate bar) has no offsetParent: shown means it has a box.
    return element && element.getClientRects().length > 0 && element.getBoundingClientRect().bottom > box.top + 0.5;
  });
  // The header's mode and Session names keep one line (OV-1515), and each footer
  // item stays whole on one line: a line breaks only between items (OV-1517).
  const lineTops = (element) => {
    const range = document.createRange();
    const walker = document.createTreeWalker(element, NodeFilter.SHOW_TEXT);
    const tops = [];
    for (let node = walker.nextNode(); node; node = walker.nextNode()) {
      range.selectNodeContents(node);
      tops.push(...[...range.getClientRects()].filter((rect) => rect.width > 0.5).map((rect) => rect.top));
    }
    return tops.filter((top, index) => tops.findIndex((other) => Math.abs(other - top) < 3) === index);
  };
  const wrappedHeaderNames = [...document.querySelectorAll('.drawing-bar [role="tab"], .app-session-label')]
    .filter((element) => element.getClientRects().length > 0 && lineTops(element).length > 1)
    .map((element) => element.textContent.trim());
  // An item keeps one line (Satoshi / Kawato split before OV-1517); the footer separates items by spacing, not "|".
  const items = [...footer.querySelectorAll('[data-footer-item]')];
  const splitItems = [
    ...(items.length === 4 ? [] : [`${items.length} footer items`]),
    ...(/\|/.test(footer.textContent) ? ['"|" separator'] : []),
    ...items.filter((item) => lineTops(item).length !== 1).map((item) => item.textContent.trim())
  ];
  return {
    names: names.length,
    outside,
    splitWords,
    wrappedHeaderNames,
    splitItems,
    pageScrollsX: document.documentElement.scrollWidth > innerWidth,
    footerHoldsText: Math.min(...content.map((rect) => rect.top)) >= box.top - 0.5 && Math.max(...content.map((rect) => rect.bottom)) <= box.bottom + 0.5,
    coveredLines,
    below,
    pageScrolls: document.documentElement.scrollHeight > innerHeight
  };
});

// Control names and automatic values in the settings pane: the Colors Apply and
// Add buttons keep their name on one line (OV-1516); a Japanese control name
// breaks between phrases, but an element that asks for break-all keeps it
// (OV-1518, OV-1522); the automatic value shown in an empty field, in a number
// field or a track slot, is a block box that ends a long value with an
// ellipsis (OV-1519, OV-1521); a closed select does too (OV-1523); the
// Chinese and Japanese wrapping rule leaves an element that asks for one line
// on one line (OV-1524 uses the text-wrap-style longhand).
const controlFit = (page) => page.evaluate(() => {
  const colors = document.querySelector('[data-settings-section="colors"]');
  colors.querySelectorAll('details').forEach((details) => { details.open = true; });
  // The text lines of an element (its icon aside).
  const lines = (element) => {
    const range = document.createRange();
    const walker = document.createTreeWalker(element, NodeFilter.SHOW_TEXT);
    const tops = [];
    for (let node = walker.nextNode(); node; node = walker.nextNode()) {
      range.selectNodeContents(node);
      tops.push(...[...range.getClientRects()].filter((rect) => rect.width > 0.5).map((rect) => rect.top));
    }
    return tops.filter((top, index) => tops.findIndex((other) => Math.abs(other - top) < 3) === index).length;
  };
  const buttons = [...colors.querySelectorAll('button:has(> .ph-magic-wand), button:has(> .ph-plus)')].filter((button) => button.getClientRects().length > 0);
  const probe = (tag, className) => {
    const element = document.createElement(tag);
    element.className = className;
    element.textContent = 'x';
    document.getElementById('app').appendChild(element);
    const style = getComputedStyle(element);
    const read = { display: style.display, textOverflow: style.textOverflow, wordBreak: style.wordBreak, wrapMode: style.textWrapMode };
    element.remove();
    return read;
  };
  const placeholders = [...document.querySelectorAll('.auto-value-placeholder')].filter((span) => span.getClientRects().length > 0);
  // The classes a track slot's Auto hint has in the markup: its ellipsis comes from the shared `truncate` rule.
  const slot = probe('span', 'track-slot-auto-placeholder truncate');
  const select = getComputedStyle(document.querySelector('header select[data-ui-language]'));
  return {
    buttons: buttons.length,
    wrappedButtons: buttons.filter((button) => lines(button) > 1).map((button) => button.textContent.trim()),
    placeholders: placeholders.length > 0,
    placeholderBoxes: [...new Set([...placeholders.map((span) => getComputedStyle(span)), slot].map((style) => `${style.display}/${style.textOverflow}`))],
    selectOverflow: select.textOverflow,
    buttonBreak: probe('button', '').wordBreak,
    breakAll: probe('h2', 'break-all').wordBreak,
    oneLine: [probe('p', 'truncate').wrapMode, probe('summary', 'whitespace-nowrap').wrapMode]
  };
});

test('rail names stay inside the rail and keep each word on one line, nothing covers the footer, and control names fit, in every language at three window sizes', async ({ page }) => {
  test.setTimeout(480_000);
  const errors = [];
  page.on('pageerror', (error) => errors.push(String(error)));
  await page.setViewportSize({ width: 1024, height: 768 });
  await openApp(page);
  for (const tag of ['zh-Hans', 'ja']) {
    await menu(page).selectOption(tag);
    await expect.poll(() => pageLanguage(page)).toBe(tag);
    await expect.poll(() => controlFit(page), { message: `${tag} at 1024x768` }).toEqual({
      buttons: 3,
      wrappedButtons: [],
      placeholders: true,
      placeholderBoxes: ['block/ellipsis'],
      selectOverflow: 'ellipsis',
      buttonBreak: tag === 'ja' ? 'auto-phrase' : 'normal',
      breakAll: 'break-all',
      oneLine: ['nowrap', 'nowrap']
    });
  }
  const viewports = [{ width: 1024, height: 768 }, { width: 1280, height: 800 }, { width: 1440, height: 900 }];
  const fit = { outside: [], splitWords: [], wrappedHeaderNames: [], splitItems: [], pageScrollsX: false, footerHoldsText: true, coveredLines: [], below: [], pageScrolls: false };
  for (const display of ['stacked', 'rail']) {
    if (display === 'rail') await page.getByRole('button', { name: 'Collapse settings to icons', exact: true }).click();
    for (const tag of display === 'rail' ? ['en', 'ja', 'zh-Hans', 'zh-Hant', 'ko', 'es', 'fr', 'pt', 'id', 'vi', 'th', 'de', 'it', 'pl', 'tr', 'ru', 'uk', 'ar', 'fa'] : ['en', 'ja']) {
      await menu(page).selectOption(tag);
      await expect.poll(() => pageLanguage(page)).toBe(tag);
      for (const viewport of viewports) {
        await page.setViewportSize(viewport);
        await expect.poll(() => railAndFooterFit(page), { message: `${display}, ${tag} at ${viewport.width}x${viewport.height}` })
          .toEqual({ ...fit, names: display === 'rail' ? 15 : 0 });
      }
    }
    await menu(page).selectOption('en');
    await page.setViewportSize(viewports[0]);
  }
  expect(errors).toEqual([]);
});

// The Japanese words in the settings pane and the footer that a line break splits (クオ / リファイア, OV-2448).
const splitJapaneseWords = (page) => page.evaluate(() => {
  const words = new Intl.Segmenter('ja', { granularity: 'word' });
  const japanese = /[\p{Script=Han}\p{Script=Hiragana}\p{Script=Katakana}]/u;
  const range = document.createRange();
  const lineTop = (node, index) => {
    range.setStart(node, index);
    range.setEnd(node, index + 1);
    return [...range.getClientRects()].find((rect) => rect.width > 0)?.top;
  };
  return [...document.querySelectorAll('.settings-pane, footer[data-app-footer]')].flatMap((root) => {
    const split = [];
    const walker = document.createTreeWalker(root, NodeFilter.SHOW_TEXT);
    for (let node = walker.nextNode(); node; node = walker.nextNode()) {
      if (!japanese.test(node.data) || node.parentElement.getClientRects().length === 0) continue;
      for (const word of words.segment(node.data)) {
        if (!word.isWordLike || !japanese.test(word.segment)) continue;
        const tops = Array.from(word.segment, (_, offset) => lineTop(node, word.index + offset)).filter((top) => top !== undefined);
        if (tops.some((top) => Math.abs(top - tops[0]) > 3)) split.push(`${word.segment} (${node.data.trim().slice(0, 24)})`);
      }
    }
    return split;
  });
});

test('Japanese hints, paragraphs and the footer break between phrases, never inside a word, at desktop and phone widths', async ({ page }) => {
  const errors = [];
  page.on('pageerror', (error) => errors.push(String(error)));
  await openApp(page);
  await menu(page).selectOption('ja');
  await expect.poll(() => pageLanguage(page)).toBe('ja');
  await page.evaluate(() => document.querySelectorAll('.settings-pane details:not(.action-menu)').forEach((details) => { details.open = true; }));
  // The color rule hint of OV-2448 shows while the new rule has no qualifier.
  await page.locator('[data-specific-rule-add] input[list="specific-rule-qualifier-options"]').fill('');
  await expect(page.locator('[data-specific-rule-qualifier-hint]')).toBeVisible();
  for (const width of [1280, 390]) {
    await page.setViewportSize({ width, height: 800 });
    await expect.poll(() => splitJapaneseWords(page), { message: `ja at ${width} px` }).toEqual([]);
  }
  expect(errors).toEqual([]);
});

test('in every language, the link beside the menu opens the feedback form with only the shown language and the gbdraw version', async ({ page }) => {
  test.setTimeout(180_000);
  const version = /^version\s*=\s*"([^"]+)"/m.exec(readFileSync(join(process.cwd(), 'pyproject.toml'), 'utf8'))[1];
  const errors = [];
  page.on('pageerror', (error) => errors.push(String(error)));
  await openApp(page);
  const link = page.locator('header .app-language a[data-translation-feedback]');
  // Beside the menu: the next element after it.
  expect(await menu(page).evaluate((select) => select.nextElementSibling?.matches('a[data-translation-feedback]'))).toBe(true);
  const tags = await menu(page).locator('option').evaluateAll((options) => options.map((option) => option.value));
  expect(tags).toHaveLength(19);
  const minTitle = await page.evaluate(async () => (await import('./js/app/header-fit.js')).SESSION_TITLE_MIN_PX);
  expect(minTitle).toBeGreaterThan(0);
  for (const tag of tags) {
    await menu(page).selectOption(tag);
    await expect.poll(() => pageLanguage(page)).toBe(tag);
    const catalog = tag === 'en' ? {} : await catalogOf(tag);
    const name = catalog['Suggest a translation fix'] ?? 'Suggest a translation fix';
    await expect(link).toBeVisible();
    await expect(link).toHaveAccessibleName(name);
    await expect(link).toHaveAttribute('title', name);
    await expect(link).toHaveAttribute('target', '_blank');
    await expect(link).toHaveAttribute('rel', 'noopener noreferrer');
    const href = new URL(await link.getAttribute('href'));
    expect(href.origin + href.pathname).toBe('https://github.com/satoshikawato/gbdraw/issues/new');
    expect([...href.searchParams]).toEqual([['template', 'translation-feedback.yml'], ['language', tag], ['version', version], ['title', `[Translation] ${tag}: `]]);
    // The header keeps one row inside the window, with the menu and the link in view (OV-1495: es, fr and pt at 1440 px).
    // OV-2177, OV-2178: from 769 px the header stays inside the window and keeps the Session title
    // SESSION_TITLE_MIN_PX wide or more, on one row or, where that row cannot, on two (en overflowed at 769 px and
    // left the title 10 px wide to 810 px). The last steps narrow the window, which the header follows too.
    for (const width of [1024, 1440, 1280, 769, 800, 850, 800]) {
      await page.setViewportSize({ width, height: 800 });
      // The header chooses its state in the page's resize event (app/header-fit.js), which can run after
      // setViewportSize returns: let it settle at each width (the same state and title width in two frames), so the
      // next, narrower width starts from that state.
      await page.evaluate((target) => new Promise((done) => {
        let last = '';
        let frames = 0;
        const step = () => {
          const header = document.querySelector('header');
          const now = `${innerWidth} ${header.getAttributeNames().join(' ')} ${header.querySelector('.app-session-button').getBoundingClientRect().width}`;
          frames = now === last && innerWidth === target ? frames + 1 : 0;
          last = now;
          if (frames >= 2) done(); else requestAnimationFrame(step);
        };
        requestAnimationFrame(step);
      }), width);
      await expect.poll(() => page.locator('header').evaluate((header, minTitle) => {
        const right = Math.max(...Array.from(header.querySelectorAll('.app-language, a[data-translation-feedback]'), (element) => element.getBoundingClientRect().right));
        // The Session caption and title button paint inside the Session block, never under the language menu (OV-1530:
        // fr at 1280 px). A box clips what it hides: a part counts only up to the right edge of a clipping ancestor.
        const block = header.querySelector('.app-session-actions');
        const clipped = (node, edge) => {
          let shown = edge;
          for (let element = node.parentElement; element && element !== block; element = element.parentElement) {
            if (getComputedStyle(element).overflowX !== 'visible') shown = Math.min(shown, element.getBoundingClientRect().right);
          }
          return shown;
        };
        const range = document.createRange();
        const parts = [...block.querySelectorAll('*')].filter((element) => element.getClientRects().length > 0)
          .map((element) => clipped(element, element.getBoundingClientRect().right));
        const walker = document.createTreeWalker(block, NodeFilter.SHOW_TEXT);
        for (let node = walker.nextNode(); node; node = walker.nextNode()) {
          range.selectNodeContents(node);
          parts.push(...[...range.getClientRects()].filter((rect) => rect.width > 0.5).map((rect) => clipped(node, rect.right)));
        }
        // The language menu bounds the block where it follows it on its row (the two-row header puts it first).
        const box = block.getBoundingClientRect();
        const language = header.querySelector('.app-language').getBoundingClientRect();
        const follows = language.left > box.left && language.top < box.bottom && box.top < language.bottom;
        const limit = Math.min(box.right, follows ? language.left : Infinity);
        return {
          inside: right <= document.documentElement.clientWidth,
          scrolls: document.documentElement.scrollWidth > document.documentElement.clientWidth,
          sessionInside: Math.max(...parts) <= limit + 0.5,
          titleUsable: header.querySelector('.app-session-button').getBoundingClientRect().width >= minTitle
        };
      }, minTitle), { message: `${tag} at ${width} px` }).toEqual({ inside: true, scrolls: false, sessionInside: true, titleUsable: true });
    }
  }
  expect(errors).toEqual([]);
});

test('storage that fails, or a catalog that cannot load, leaves English and the app usable', async ({ browser, baseURL }) => {
  test.setTimeout(300_000);
  const ja = await catalogOf('ja');
  const context = await browser.newContext({ baseURL, locale: 'ja-JP', viewport: { width: 1280, height: 800 } });
  try {
    // Storage that throws on every access: English, and a choice still applies to this page.
    const blocked = await context.newPage();
    const errors = [];
    blocked.on('pageerror', (error) => errors.push(String(error)));
    await blocked.addInitScript(() => {
      Object.defineProperty(window, 'localStorage', {
        configurable: true,
        get() { throw new DOMException('The operation is insecure.', 'SecurityError'); }
      });
    });
    await openApp(blocked);
    await expect.poll(() => pageLanguage(blocked)).toBe('en');
    await menu(blocked).selectOption('ja');
    await expect(loadButton(blocked)).toHaveAccessibleName(ja['Load Session']);
    await openApp(blocked);
    await expect.poll(() => pageLanguage(blocked)).toBe('en');
    await expect(loadButton(blocked)).toHaveAccessibleName('Load Session');
    expect(errors).toEqual([]);

    // A stored Japanese whose catalog fails to load: the app boots in English, and the menu says so.
    const offline = await context.newPage();
    offline.on('pageerror', (error) => errors.push(String(error)));
    await offline.route('**/js/utils/i18n-catalogs/*.js', (route) => route.abort());
    await offline.goto('/gbdraw/web/index.html', { waitUntil: 'domcontentloaded' });
    await offline.evaluate((key) => localStorage.setItem(key, 'ja'), LANGUAGE_KEY);
    await openApp(offline, { checkErrors: false });
    await expect.poll(() => pageLanguage(offline)).toBe('en');
    await expect(menu(offline)).toHaveValue('en');
    await expect(loadButton(offline)).toHaveAccessibleName('Load Session');
    // Choosing it again keeps English and the menu shows English.
    await menu(offline).selectOption('zh-Hans');
    await expect(menu(offline)).toHaveValue('en');
    await expect.poll(() => pageLanguage(offline)).toBe('en');
    expect(await offline.evaluate((key) => localStorage.getItem(key), LANGUAGE_KEY)).toBe('ja');
    expect(errors).toEqual([]);
  } finally {
    await context.close();
  }
});
