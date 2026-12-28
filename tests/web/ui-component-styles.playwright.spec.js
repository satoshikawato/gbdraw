// UI-01: the component rules (.card, .form-input, .btn, ...) take effect. They live in
// css/tailwind.input.css, which tools/generate_web_tailwind_css.mjs compiles into the
// linked css/tailwind.css; @apply in a plain <style> was dropped and inputs had no frame.
// The rules that refine .form-input must follow it in the same layer, or the compact
// fields clip their text and the "(auto)" values drawn behind transparent inputs disappear.
// Checks of the Web GUI audit 2026-10-05 (PLAN §2.3) at a desktop and a phone width,
// with HmmtDNA and a Depth TSV loaded, a custom track stack, Label Mode Out, and every
// disclosure open.
// G02 (UI-06): hints use .ui-hint; every visible text in the settings pane is 11 px or
// more and reaches 4.5:1 on its own background (icons of icon-only buttons 3:1).
// G03 (UI-13, TK-11): the pane does not scroll sideways or leave a gap above the
// Generate bar, the Custom Track Slots title is not cut, and no track-row control
// overlaps another or leaves its row.
// GX-01, GX-12: a pending Session operation disables every settings control, and a
// disabled field looks disabled.
// UI-08: an upload zone whose file failed inspection does not look ready.
// Loader (Owner decision 2026-10-11): every loading place draws the logo in one stroke;
// its finished frame is the logo, black, and white on the filled Generate button.
const { test, expect } = require('@playwright/test');
const { readFileSync } = require('node:fs');
const { join } = require('node:path');
const { openApp, reveal } = require('./helpers/app-lifecycle.cjs');
const { showDrawing } = require('./helpers/drawing-bar.cjs');
const { circularFileInput } = require('./helpers/circular-inputs.cjs');
const { addBlankLinearFiles } = require('./helpers/linear-inputs.cjs');

const genbank = readFileSync(join(__dirname, '../test_inputs/HmmtDNA.gbk'));
const depthTsv = ['reference_name\tposition\tdepth', 'NC_012920.1\t1\t10', 'NC_012920.1\t8000\t20', ''].join('\n');

// Text that may stay under the 11 px floor, with the reason. Inactive text (a disabled
// control, its label, or a dimmed group whose controls are all disabled) is exempt
// from the contrast floor, as WCAG 1.4.3 exempts inactive components.
const SMALL_TEXT_EXCEPTIONS = [];

const openAllDetails = (page) => page.evaluate(() => {
  document.querySelectorAll('details').forEach((details) => { details.open = true; });
});

const prepare = async (page) => {
  await openApp(page);
  await page.evaluate((text) => {
    window.__GBDRAW_APP__.setCircularDepthFile(0, new File([text], 'sample.depth.tsv', { type: 'text/plain' }));
  }, depthTsv);
  await circularFileInput(page, 'gb')
    .setInputFiles({ name: 'HmmtDNA.gbk', mimeType: 'text/plain', buffer: genbank });
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length),
    { timeout: 120_000 }).toBeGreaterThan(0);
  const panelButton = page.locator('button[aria-controls="circular-custom-track-slots-panel"]');
  await reveal(panelButton);
  if (await panelButton.getAttribute('aria-expanded') !== 'true') await panelButton.click();
  const useStack = page.locator('#circular-custom-track-slots-panel').locator('..')
    .getByLabel('Use custom stack', { exact: true });
  if (!await useStack.isChecked()) await useStack.check();
  await openAllDetails(page);
  await page.locator('#circular-label-mode').selectOption('out');
  await openAllDetails(page);
  await expect(page.locator('[data-capture^="circular-track-slot-"]').first()).toBeVisible();
};

// A custom stack with Depth, skew, and annotation rows (Linear: Features, GC, skew, Depth).
const stackWithEveryRowKind = async (page, mode) => {
  await openApp(page);
  if (mode === 'linear') await showDrawing(page, { kind: 'linear' });
  await page.evaluate(({ mode, genbank, depthTsv }) => {
    const app = window.__GBDRAW_APP__;
    const file = (text, name) => new File([text], name, { type: 'text/plain' });
    if (mode === 'linear') {
      app.setLinearInputType('gb');
      app.setLinearSeqPrimaryFile(0, 'gb', file(genbank, 'HmmtDNA.gbk'));
      app.setLinearDepthFile(app.linearSeqs[0], 0, file(depthTsv, 'sample.depth.tsv'));
    } else {
      app.setCircularDepthFile(0, file(depthTsv, 'sample.depth.tsv'));
    }
  }, { mode, genbank: genbank.toString('utf8'), depthTsv });
  if (mode === 'circular') {
    await circularFileInput(page, 'gb')
      .setInputFiles({ name: 'HmmtDNA.gbk', mimeType: 'text/plain', buffer: genbank });
    await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length),
      { timeout: 120_000 }).toBeGreaterThan(0);
  }
  await openAllDetails(page);
  const annotations = page.locator('details').filter({ has: page.locator('summary[aria-label="Region Annotations"]') });
  await annotations.getByRole('button', { name: 'Add annotation set' }).click();
  const panelButton = page.locator(`button[aria-controls="${mode}-custom-track-slots-panel"]`);
  await reveal(panelButton);
  if (await panelButton.getAttribute('aria-expanded') !== 'true') await panelButton.click();
  const useStack = page.locator(`#${mode}-custom-track-slots-panel`).locator('..')
    .getByLabel('Use custom stack', { exact: true });
  if (!await useStack.isChecked()) await useStack.check();
  if (mode === 'linear') {
    // The Linear stack starts from Features only; Reset copies GC, skew, and Depth into it.
    await page.evaluate(() => Object.assign(window.__GBDRAW_APP__.form, { show_gc: true, show_skew: true, show_depth: true }));
    page.once('dialog', (dialog) => dialog.accept());
    await useStack.locator('xpath=ancestor::div[1]').locator('button', { hasText: 'Reset' }).click();
  }
  const panel = page.locator(`#${mode}-custom-track-slots-panel`);
  await panel.getByLabel(`New ${mode} track renderer`, { exact: true }).selectOption('annotations');
  await panel.getByRole('button', { name: 'Add track' }).click();
  await expect(page.locator(`[data-capture^="${mode}-track-slot-"]`)).not.toHaveCount(0);
};

// Computed styles of the visible controls and text levels, after finite CSS
// transitions end (.btn fades its opacity when a row button becomes enabled).
const measure = async (page) => {
  await page.waitForFunction(() => document.getAnimations()
    .every((animation) => animation.playState !== 'running' || animation.effect?.getTiming().iterations === Infinity));
  return page.evaluate((smallTextExceptions) => {
    const auditSettingsPane = () => {
      const pane = document.querySelector('.settings-pane');
      const shown = (element) => element.checkVisibility({ visibilityProperty: true, opacityProperty: true })
        && element.getClientRects().length > 0;
      const rgba = (value) => {
        const parts = (value.match(/rgba?\(([^)]+)\)/)?.[1] || '0 0 0 0').split(/[\s,/]+/).filter(Boolean).map(Number);
        return { r: parts[0], g: parts[1], b: parts[2], a: parts.length > 3 ? parts[3] : 1 };
      };
      const over = (top, bottom) => ({
        r: top.r * top.a + bottom.r * (1 - top.a),
        g: top.g * top.a + bottom.g * (1 - top.a),
        b: top.b * top.a + bottom.b * (1 - top.a),
        a: 1
      });
      const luminance = ({ r, g, b }) => [r, g, b].map((v) => v / 255)
        .map((v) => (v <= 0.03928 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4))
        .reduce((sum, v, i) => sum + v * [0.2126, 0.7152, 0.0722][i], 0);
      const ratio = (a, b) => {
        const [hi, lo] = [luminance(a), luminance(b)].sort((x, y) => y - x);
        return (hi + 0.05) / (lo + 0.05);
      };
      // The color painted behind an element: its own and its ancestors' backgrounds over white.
      const backdrop = (element) => {
        const layers = [];
        for (let node = element; node; node = node.parentElement) layers.push(rgba(getComputedStyle(node).backgroundColor));
        return layers.reverse().reduce((under, layer) => (layer.a > 0 ? over(layer, under) : under), { r: 255, g: 255, b: 255, a: 1 });
      };
      const opacity = (element) => {
        let value = 1;
        for (let node = element; node; node = node.parentElement) value *= Number(getComputedStyle(node).opacity);
        return value;
      };
      const contrast = (element, color = rgba(getComputedStyle(element).color)) => {
        const behind = backdrop(element);
        return ratio(over({ ...color, a: color.a * opacity(element) }, behind), behind);
      };
      const CONTROLS = 'input:not([type="hidden"]), select, textarea, button';
      const inactive = (element) => {
        if (element.closest(':disabled, [aria-disabled="true"]')) return true;
        // The "(auto)" value or unit drawn with a disabled track slot field.
        if (element.matches('.track-slot-auto-placeholder, .track-slot-unit-suffix')
          && element.parentElement.querySelector(':scope > :disabled')) return true;
        const label = element.closest('label');
        const labelled = label && (label.control || label.querySelector(CONTROLS));
        if (labelled?.disabled) return true;
        // A dimmed group whose controls are all disabled (its help tips still open; the
        // Circular single-record group while Multi-Record Canvas is on, for example).
        for (let node = element; node && node !== pane; node = node.parentElement) {
          if (Number(getComputedStyle(node).opacity) < 1) {
            const controls = Array.from(node.querySelectorAll(CONTROLS)).filter((control) => shown(control) && !control.closest('.help-tip'));
            return controls.length > 0 && controls.every((control) => control.disabled);
          }
        }
        return false;
      };
      const describe = (element, text) => `${text.slice(0, 48)} <${element.tagName.toLowerCase()} class="${(element.getAttribute('class') || '').slice(0, 70)}">`;
      const small = [];
      const faint = [];
      const walker = document.createTreeWalker(pane, NodeFilter.SHOW_TEXT);
      for (let node = walker.nextNode(); node; node = walker.nextNode()) {
        const text = node.textContent.replace(/\s+/g, ' ').trim();
        const element = node.parentElement;
        if (!text || !element || element.closest('select, textarea, .sr-only') || !shown(element)) continue;
        const range = document.createRange();
        range.selectNodeContents(node);
        if (!Array.from(range.getClientRects()).some((rect) => rect.width > 1 && rect.height > 1)) continue;
        const size = Number.parseFloat(getComputedStyle(element).fontSize);
        if (size < 11 && !smallTextExceptions.some((selector) => element.closest(selector))) small.push(`${size}px ${describe(element, text)}`);
        const value = contrast(element);
        if (value < 4.5 && !inactive(element)) faint.push(`${value.toFixed(2)} ${describe(element, text)}`);
      }
      // An empty field's automatic value is its hint (OV-4015): the hint's color against the field.
      for (const field of pane.querySelectorAll('.auto-value-input:placeholder-shown')) {
        if (!field.placeholder || !shown(field) || inactive(field)) continue;
        const value = contrast(field, rgba(getComputedStyle(field, '::placeholder').color));
        if (value < 4.5) faint.push(`${value.toFixed(2)} ${describe(field, field.placeholder)}`);
      }
      // Icon-only buttons: the glyph is non-text content (WCAG 1.4.11, 3:1).
      const faintIcons = Array.from(pane.querySelectorAll('button')).filter(shown)
        .filter((button) => !inactive(button) && !button.textContent.trim() && button.querySelector('i.ph'))
        .map((button) => ({ button, value: contrast(button.querySelector('i.ph')) }))
        .filter(({ value }) => value < 3)
        .map(({ button, value }) => `${value.toFixed(2)} ${button.getAttribute('aria-label') || button.className}`);
      return { smallText: small, faintText: faint, faintIcons };
    };
    const auditPaneLayout = () => {
      const scroll = document.querySelector('.settings-scroll');
      const bar = document.querySelector('.generate-bar');
      const shown = (element) => element.checkVisibility({ visibilityProperty: true, opacityProperty: true })
        && element.getClientRects().length > 0;
      const CONTROLS = 'input:not([type="hidden"]), select, textarea, button';
      // Track-row controls stay inside their row and apart from each other (TK-11).
      const rowProblems = [];
      for (const row of document.querySelectorAll('[data-capture^="circular-track-slot-"]')) {
        if (!shown(row)) continue;
        const box = row.getBoundingClientRect();
        const name = (control) => control.getAttribute('aria-label') || control.getAttribute('title') || control.type;
        const controls = Array.from(row.querySelectorAll(CONTROLS)).filter(shown)
          .map((control) => ({ control, rect: control.getBoundingClientRect() }));
        for (const { control, rect } of controls) {
          if (rect.left < box.left - 0.5 || rect.right > box.right + 0.5) rowProblems.push(`${row.dataset.capture}: ${name(control)} leaves the row`);
        }
        controls.forEach((a, i) => controls.slice(i + 1).forEach((b) => {
          const width = Math.min(a.rect.right, b.rect.right) - Math.max(a.rect.left, b.rect.left);
          const height = Math.min(a.rect.bottom, b.rect.bottom) - Math.max(a.rect.top, b.rect.top);
          if (width > 1 && height > 1) rowProblems.push(`${row.dataset.capture}: ${name(a.control)} overlaps ${name(b.control)}`);
        }));
      }
      const title = Array.from(document.querySelectorAll('button[aria-controls="circular-custom-track-slots-panel"] span'))
        .find((span) => span.textContent.trim() === 'Custom Track Slots');
      const fixedBar = getComputedStyle(bar).position === 'fixed' && getComputedStyle(scroll).overflowY === 'auto';
      return {
        rowProblems,
        paneOverflowX: scroll.scrollWidth - scroll.clientWidth,
        titleCut: title ? title.scrollWidth - title.clientWidth : null,
        // Space between the end of the scrolling settings and the fixed Generate bar (desktop layout).
        barGap: fixedBar ? Math.round(bar.getBoundingClientRect().top - scroll.getBoundingClientRect().bottom) : null
      };
    };
    const NON_TEXT = new Set(['checkbox', 'radio', 'range', 'color', 'file', 'button', 'submit', 'reset', 'image']);
    const visible = (element) => element.checkVisibility({ visibilityProperty: true })
      && element.getClientRects().length > 0;
    const px = (value) => Number.parseFloat(value);
    const name = (element) => element.getAttribute('aria-label') || element.id || element.className;
    const all = (selector) => Array.from(document.querySelectorAll(selector)).filter(visible);
    const level = (selector) => [...new Set(all(selector).map((element) => {
      const style = getComputedStyle(element);
      return `${style.fontSize} ${style.fontWeight} ${style.textTransform}`;
    }))].sort();
    const textControls = all('input, select').filter((element) => !NON_TEXT.has(element.type));
    const overlays = all('.track-slot-geometry-input');
    return {
      lang: document.documentElement.lang,
      formInputBorder: getComputedStyle(document.querySelector('.form-input')).borderTopWidth,
      cardRadius: px(getComputedStyle(document.querySelector('.card')).borderTopLeftRadius),
      textControls: textControls.length,
      clipped: textControls.filter((element) => {
        const style = getComputedStyle(element);
        return element.clientHeight - px(style.paddingTop) - px(style.paddingBottom) < px(style.fontSize) * 1.05;
      }).map(name),
      overlays: overlays.length,
      opaqueOverlays: overlays
        .filter((element) => getComputedStyle(element).backgroundColor !== 'rgba(0, 0, 0, 0)').map(name),
      cardTitles: level('.settings-scroll .card > .card-header, .settings-scroll .card > details > summary'),
      groupHeadings: level('.settings-scroll h4'),
      fieldLabels: level('.settings-scroll .input-label'),
      ...auditSettingsPane(),
      ...auditPaneLayout(),
      hints: all('.settings-scroll .ui-hint').map((element) => {
        const style = getComputedStyle(element);
        return {
          size: px(style.fontSize),
          lineHeight: px(style.lineHeight) / px(style.fontSize),
          color: style.color,
          transform: style.textTransform
        };
      })
    };
  }, SMALL_TEXT_EXCEPTIONS);
};

for (const viewport of [{ width: 1280, height: 800 }, { width: 390, height: 844 }]) {
  test.describe(() => {
    test.use({ viewport });

    test(`at ${viewport.width} px the component rules apply, no control clips its text, and the type levels hold (UI-01)`, async ({ page }) => {
      test.setTimeout(240_000);
      await prepare(page);
      const result = await measure(page);

      expect.soft(result.lang, 'the page language (UI-05)').toBe('en');
      // 1. The component layer is compiled.
      expect.soft(result.formInputBorder, '.form-input has its 1 px frame').toBe('1px');
      expect.soft(result.cardRadius, '.card has rounded corners').toBeGreaterThan(0);
      // 2. Every visible text input and select shows a full line of text.
      expect(result.textControls).toBeGreaterThan(50);
      expect.soft(result.clipped, 'controls whose content box is shorter than their text').toEqual([]);
      // 3. The "(auto)" values behind the track slot inputs stay visible.
      expect(result.overlays).toBeGreaterThan(0);
      expect.soft(result.opaqueOverlays, 'track slot inputs with an opaque background').toEqual([]);
      // 4. Type levels: card title 14 px; group heading 11 px uppercase; field label
      // 12 px, or 11 px where a compact label keeps text-[10px] under the 11 px floor;
      // hint 11 px or more in the muted color.
      expect.soft(result.cardTitles, 'card titles').toEqual(['14px 600 none']);
      expect.soft(result.groupHeadings, 'group headings').toEqual(['11px 600 uppercase']);
      expect.soft(result.fieldLabels, 'field labels').toContain('12px 500 none');
      expect.soft(result.fieldLabels.filter((value) => !['11px 500 none', '12px 500 none'].includes(value)),
        'field labels other than 11-12 px, medium, sentence case').toEqual([]);
      expect(result.hints.length).toBeGreaterThan(0);
      expect.soft(result.hints.filter((hint) => hint.size < 11 || hint.transform !== 'none'
        || hint.color !== 'rgb(100, 116, 139)' || Math.abs(hint.lineHeight - 1.45) > 0.01), 'hints').toEqual([]);
      // 5. Text size and contrast in the settings pane (UI-06).
      expect.soft(result.smallText, 'text under 11 px').toEqual([]);
      expect.soft(result.faintText, 'text under 4.5:1').toEqual([]);
      expect.soft(result.faintIcons, 'icon-only buttons under 3:1').toEqual([]);
      // 6. Layout (UI-13, TK-11).
      expect.soft(result.paneOverflowX, 'settings pane horizontal overflow').toBeLessThanOrEqual(0);
      expect.soft(result.titleCut, 'Custom Track Slots title cut').toBe(0);
      if (result.barGap !== null) {
        expect.soft(result.barGap, 'gap above the Generate bar').toBeGreaterThanOrEqual(0);
        expect.soft(result.barGap, 'gap above the Generate bar').toBeLessThanOrEqual(8);
      }
      expect.soft(result.rowProblems, 'track-row controls').toEqual([]);
    });
  });
}

test('linear: every visible settings text is 11 px or more and 4.5:1 (UI-06)', async ({ page }) => {
  test.setTimeout(240_000);
  await stackWithEveryRowKind(page, 'linear');
  await openAllDetails(page);
  const result = await measure(page);
  expect(result.textControls).toBeGreaterThan(30);
  expect.soft(result.smallText, 'text under 11 px').toEqual([]);
  expect.soft(result.faintText, 'text under 4.5:1').toEqual([]);
  expect.soft(result.faintIcons, 'icon-only buttons under 3:1').toEqual([]);
});

// A .hint-width-field's hidden copy sets the field's width only (OV-4014): with the copy at no height or at its own,
// every shown cell is as tall, so a select keeps its own height (a select draws its text at the normal line height, its copy at the
// line height of the text classes). The track row head keeps the renderer select at its own height beside the taller id
// field, as its grid did.
test('a field sized by its hidden width copy keeps its own height (OV-4014)', async ({ page }) => {
  test.setTimeout(240_000);
  for (const mode of ['circular', 'linear']) {
    await stackWithEveryRowKind(page, mode);
    await openAllDetails(page);
    const result = await page.evaluate(() => {
      const shown = (element) => element.getClientRects().length > 0;
      const name = (field) => field.getAttribute('aria-label') || field.id || field.className;
      const grown = [];
      for (const cell of document.querySelectorAll('.hint-width-field')) {
        const copy = cell.querySelector(':scope > [data-hint-width]');
        const field = cell.querySelector(':scope > :is(input, select)');
        if (!shown(cell) || !copy || !field) continue;
        const withCopy = cell.getBoundingClientRect().height;
        // A copy at no height keeps its width, so the cell's width and its row's wrapping stay as they are.
        copy.style.height = '0px';
        const flatCopy = cell.getBoundingClientRect().height;
        copy.style.height = '';
        if (Math.abs(withCopy - flatCopy) > 0.01) grown.push(`${name(field)}: ${withCopy} px, ${flatCopy} px with its copy at no height`);
      }
      const stretched = [];
      for (const select of document.querySelectorAll('.track-slot-row-head select')) {
        if (!shown(select)) continue;
        const alone = select.cloneNode(true);
        alone.style.width = `${select.getBoundingClientRect().width}px`;
        select.closest('.track-slot-row-head').parentElement.append(alone);
        const own = alone.getBoundingClientRect().height;
        alone.remove();
        const height = select.getBoundingClientRect().height;
        if (Math.abs(height - own) > 0.01) stretched.push(`${name(select)}: ${height} px, ${own} px on its own`);
      }
      return { cells: document.querySelectorAll('.hint-width-field').length, grown, stretched };
    });
    expect(result.cells, `${mode} hint-width fields`).toBeGreaterThan(20);
    expect.soft(result.grown, `${mode} cells grown by their copy`).toEqual([]);
    expect.soft(result.stretched, `${mode} row-head selects stretched`).toEqual([]);
  }
});

// GX-01, GX-12: while a Session operation runs, the settings setters refuse edits (and a
// field bound with v-model would write in the middle of the operation), so every control
// in the settings panel must look and be disabled, as docs/REFERENCE/web-app.md states;
// an enabled one would show the typed value and silently drop it when the operation
// ends. Controls that stay enabled:
const BUSY_ENABLED_CONTROLS = {
  selectors: [
    // Disclosures and links to another setting change only what the panel shows.
    'button[aria-expanded]',
    'button[aria-controls]',
    // Exports read the settings and change nothing.
    'button:has(.ph-download-simple)'
  ],
  // Links to another setting without aria-controls (they focus that setting).
  names: ['Show Multi-Record Canvas setting', 'Show Ticks slot']
};

for (const mode of ['circular', 'linear']) {
  test(`${mode}: a pending Session operation disables every settings control (GX-01, GX-12)`, async ({ page }) => {
    test.setTimeout(300_000);
    await stackWithEveryRowKind(page, mode);
    const renderers = await page.evaluate((mode) => window.__GBDRAW_APP__.adv[`${mode}_track_slots`]
      .map((slot) => slot.renderer), mode);
    expect(renderers).toEqual(expect.arrayContaining(['depth', 'annotations', 'dinucleotide_skew']));
    // An annotation row shows its style colors, and labels on show the label filters;
    // Linear also shows a second file's defaults, the Collinear settings, and the record rows.
    await page.getByRole('button', { name: 'Coordinates', exact: true }).click();
    await page.locator(mode === 'linear' ? '#linear-show-labels' : '#circular-label-mode')
      .selectOption(mode === 'linear' ? 'all' : 'out');
    if (mode === 'linear') {
      await addBlankLinearFiles(page, 1);
      await page.evaluate(() => window.__GBDRAW_APP__.setLinearComparisonGlobalAction('losat'));
      await openAllDetails(page);
      await page.getByRole('group', { name: 'LOSAT Mode' }).getByRole('button', { name: 'LOSATP', exact: true }).click();
      await page.getByRole('combobox', { name: 'LOSATP mode' }).selectOption('collinear');
      await page.getByLabel('Arrange in rows', { exact: true }).check();
    }
    await page.evaluate(() => { window.__GBDRAW_APP__.sessionSavePending = true; });
    await openAllDetails(page);
    const enabledControls = () => page.evaluate(({ selectors, names }) => Array
      .from(document.querySelectorAll('.settings-pane :is(input, select, textarea, button)'))
      // `:disabled` also holds for a control in a disabled fieldset (the Sequence search panel's).
      .filter((control) => control.checkVisibility() && !control.closest('.help-tip')
        && !control.matches(':disabled') && control.getAttribute('aria-disabled') !== 'true')
      .map((control) => ({ control, name: control.getAttribute('aria-label') || control.textContent.trim() }))
      .filter(({ control, name }) => !selectors.some((selector) => control.matches(selector)) && !names.includes(name))
      .map(({ control, name }) => name || control.outerHTML.slice(0, 80)), BUSY_ENABLED_CONTROLS);
    const enabled = await enabledControls();
    // A disabled field, and so its automatic value (its hint), must also look disabled
    // (.form-input fades its opacity).
    await page.waitForFunction(() => document.getAnimations()
      .every((animation) => animation.playState !== 'running' || animation.effect?.getTiming().iterations === Infinity));
    const undimmed = await page.evaluate(() => Array
      .from(document.querySelectorAll('.settings-pane .form-input:disabled'))
      .filter((element) => element.checkVisibility() && Number(getComputedStyle(element).opacity) >= 1)
      .map((element) => element.getAttribute('aria-label') || element.textContent.trim() || element.outerHTML.slice(0, 80)));
    // A Linear File card still folds (its header line changes only what the panel shows),
    // and the move buttons on a folded header line are disabled too.
    let enabledFolded = [];
    if (mode === 'linear') {
      const fold = page.locator('[data-linear-source-fold]').first();
      await fold.locator(':scope > summary').click();
      await expect(fold).toHaveJSProperty('open', false);
      // The header line's move buttons follow its disclosure (outside the summary).
      await expect(fold.locator('xpath=following-sibling::div[contains(concat(" ", @class, " "), " file-card-actions ")]//button[@data-linear-source-move]')).toHaveCount(2);
      enabledFolded = await enabledControls();
    }
    await page.evaluate(() => { window.__GBDRAW_APP__.sessionSavePending = false; });
    expect(enabled).toEqual([]);
    expect(enabledFolded, 'enabled controls with a File card folded').toEqual([]);
    expect(undimmed, 'disabled fields that look enabled').toEqual([]);
  });
}

// UI-08: a chosen file whose inspection failed shows an error state (no check icon);
// the inspection message below the zone explains why.
test('an upload zone whose file failed inspection does not look ready (UI-08)', async ({ page }) => {
  test.setTimeout(240_000);
  await openApp(page);
  // A Circular file is shown by its File card, which folds to its header line:
  // the chip there shows the file's state.
  const zone = page.locator('[data-circular-source-card]').first().locator('.file-card-chip');
  await circularFileInput(page, 'gb')
    .setInputFiles({ name: 'bad.gbk', mimeType: 'text/plain', buffer: Buffer.from('hello world\n') });
  await expect(page.locator('[data-circular-discovery-status]')).toContainText('No records were found', { timeout: 120_000 });
  await expect(zone).toHaveClass(/\bfailed\b/);
  await expect(zone.locator('.ph-check-circle')).toHaveCount(0);
  await expect(zone).toContainText('bad.gbk');
  // The zone animates its colors; the final border is the danger line color.
  await expect(zone).toHaveCSS('border-top-color', 'rgb(252, 165, 165)');

  await circularFileInput(page, 'gb')
    .setInputFiles({ name: 'HmmtDNA.gbk', mimeType: 'text/plain', buffer: genbank });
  await expect(page.locator('[data-circular-discovery-status]')).toContainText(/source records? inspected/, { timeout: 120_000 });
  await expect(zone).not.toHaveClass(/\bfailed\b/);
  await expect(zone.locator('.ph-check-circle')).toHaveCount(1);

  await showDrawing(page, { kind: 'linear' });
  await page.getByTestId('linear-genbank-1')
    .setInputFiles({ name: 'bad.gbk', mimeType: 'text/plain', buffer: Buffer.from('hello world\n') });
  const linearZone = page.getByRole('button', { name: 'Choose GenBank / DDBJ File', exact: true }).first();
  await expect(linearZone).toHaveClass(/\bfailed\b/, { timeout: 120_000 });
  await expect(linearZone.locator('.ph-check-circle')).toHaveCount(0);
});

// OV-600: a file name wider than the zone is cut at its end with an ellipsis and the
// icon stays, in the ready and the failed row; the pointer on the name shows it whole in the
// house tooltip (app/field-hint.js), which stands in for the native title the name had before.
// A folded File header's chip cuts the name's start instead and shows its end whole (D-16).
test('an upload zone cuts a long file name at its end and keeps its icon (OV-600)', async ({ page }) => {
  test.setTimeout(240_000);
  await openApp(page);
  const longName = `${'a-very-long-genbank-file-name-'.repeat(6)}.gbk`;
  const shown = (zone) => zone.evaluate((element) => {
    const box = element.getBoundingClientRect();
    const inside = (child) => {
      const rect = child.getBoundingClientRect();
      return rect.width > 0 && rect.left >= box.left && rect.right <= box.right;
    };
    // The name the tooltip shows whole: the zone's name, or the chip's name start (D-16), after the icon.
    const name = element.querySelector('i + [data-cut-text], i + * > [data-cut-text]');
    const end = element.querySelector('[data-file-name-end]');
    return {
      icon: inside(element.querySelector('i')), name: inside(name), cut: name.scrollWidth > name.clientWidth,
      overflow: getComputedStyle(name).textOverflow,
      end: end && inside(end) && end.scrollWidth <= end.clientWidth ? end.textContent : null
    };
  });
  const cutAtTheEnd = { icon: true, name: true, cut: true, overflow: 'ellipsis', end: null };
  const chipKeepsTheEnd = { ...cutAtTheEnd, end: 'ame-.gbk' };
  const tooltip = page.locator('.ui-tooltip');
  const hoverShowsWhole = async (zone) => {
    await zone.locator('[data-cut-text]').hover();
    await expect(tooltip).toHaveText(longName);
    await page.mouse.move(0, 0);
    await expect(tooltip).toHaveCount(0);
  };

  // A Circular file is shown by the chip on its File card's header line.
  const zone = page.locator('[data-circular-source-card]').first().locator('.file-card-chip');
  await circularFileInput(page, 'gb')
    .setInputFiles({ name: longName, mimeType: 'text/plain', buffer: Buffer.from('hello world\n') });
  await expect(zone).toHaveClass(/\bfailed\b/, { timeout: 120_000 });
  await expect(zone).toContainText(longName);
  expect(await shown(zone), 'Circular, failed').toEqual(chipKeepsTheEnd);
  await hoverShowsWhole(zone);
  await circularFileInput(page, 'gb')
    .setInputFiles({ name: longName, mimeType: 'text/plain', buffer: genbank });
  await expect(zone.locator('.ph-check-circle')).toHaveCount(1, { timeout: 120_000 });
  await expect(zone).not.toHaveClass(/\bfailed\b/);
  expect(await shown(zone), 'Circular, ready').toEqual(chipKeepsTheEnd);
  await hoverShowsWhole(zone);

  await showDrawing(page, { kind: 'linear' });
  const linearZone = page.getByRole('button', { name: 'Choose GenBank / DDBJ File', exact: true }).first();
  await page.getByTestId('linear-genbank-1')
    .setInputFiles({ name: longName, mimeType: 'text/plain', buffer: genbank });
  await expect(linearZone).toHaveClass(/\bready\b/, { timeout: 120_000 });
  expect(await shown(linearZone), 'Linear, ready').toEqual(cutAtTheEnd);
  await hoverShowsWhole(linearZone);
  await page.getByTestId('linear-genbank-1')
    .setInputFiles({ name: longName, mimeType: 'text/plain', buffer: Buffer.from('hello world\n') });
  await expect(linearZone).toHaveClass(/\bfailed\b/, { timeout: 120_000 });
  expect(await shown(linearZone), 'Linear, failed').toEqual(cutAtTheEnd);
  await hoverShowsWhole(linearZone);
});

// Loader (Owner decision 2026-10-11). The boot splash stays up while app.js is blocked.
const openBootSplash = async (page) => {
  await page.route('**/js/app.js*', (route) => route.abort());
  await page.goto('/gbdraw/web/index.html');
  return page.locator('#app-boot-splash .gbdraw-loader');
};

// Compares the dark pixels of two element screenshots over their common size. The loader
// outlines each part with a 0.175-unit hairline (under 0.2 px at these sizes), and a
// reference may sit a subpixel off, so a dark pixel counts as matching when the other
// image is dark within 1 px. `inked` counts the reference's (the second's) dark pixels.
const compareInk = async (context, screenshots) => {
  const scratch = await context.newPage();
  const result = await scratch.evaluate(async (sources) => {
    const images = await Promise.all(sources.map(async (source) => {
      const image = new Image();
      image.src = source;
      await image.decode();
      return image;
    }));
    const width = Math.min(...images.map((image) => image.width));
    const height = Math.min(...images.map((image) => image.height));
    const dark = images.map((image) => {
      const canvas = Object.assign(document.createElement('canvas'), { width, height });
      const context = canvas.getContext('2d');
      context.drawImage(image, 0, 0);
      const { data } = context.getImageData(0, 0, width, height);
      return Array.from({ length: width * height }, (_, index) => data[index * 4] < 128);
    });
    const nearDark = (pixels, index) => [-width - 1, -width, -width + 1, -1, 0, 1, width - 1, width, width + 1]
      .some((offset) => pixels[index + offset]);
    const unmatched = (from, to) => from.filter((value, index) => value && !nearDark(to, index)).length;
    return { inked: dark[1].filter(Boolean).length, differing: unmatched(dark[0], dark[1]) + unmatched(dark[1], dark[0]) };
  }, screenshots.map((png) => `data:image/png;base64,${png.toString('base64')}`));
  await scratch.close();
  return result;
};

test('the loader\'s finished frame is the logo asset (reduced motion)', async ({ browser }) => {
  const context = await browser.newContext({ reducedMotion: 'reduce' });
  const page = await context.newPage();
  const loader = await openBootSplash(page);
  await expect(loader).toBeVisible();
  expect(await loader.evaluate((element) => element.getAnimations().length)).toBe(0);
  // The reference is the logo asset itself, cropped to the loader's viewBox.
  await page.evaluate(async () => {
    const loader = document.querySelector('#app-boot-splash .gbdraw-loader');
    Object.assign(loader.style, { width: '128px', height: '128px' });
    const asset = await (await fetch('./assets/gbdraw-logo.svg')).text();
    const cropped = asset.replace(/viewBox="[^"]+"/, `viewBox="${loader.getAttribute('viewBox')}"`);
    const logo = Object.assign(document.createElement('img'), {
      src: URL.createObjectURL(new Blob([cropped], { type: 'image/svg+xml' })), id: 'reference-logo'
    });
    Object.assign(logo.style, { width: '128px', height: '128px' });
    loader.after(logo);
  });
  await expect.poll(() => page.evaluate(() => document.getElementById('reference-logo').complete)).toBe(true);
  const { inked, differing } = await compareInk(context,
    [await loader.screenshot(), await page.locator('#reference-logo').screenshot()]);
  expect(inked).toBeGreaterThan(1000);
  expect(differing / inked).toBeLessThan(0.01);
  await context.close();
});

test('the outlined title logo and the boot splash with the loader as its mark match the title artwork (reduced motion)', async ({ browser }) => {
  // Tall enough for three logos at 3 px per unit and the splash text.
  const context = await browser.newContext({ reducedMotion: 'reduce', viewport: { width: 1400, height: 1300 } });
  const page = await context.newPage();
  const loader = await openBootSplash(page);
  await expect(loader).toBeVisible();
  // One logo: the image beside the loader shows the word only.
  await expect(page.locator('#app-boot-splash img')).toHaveAttribute('src', './assets/gbdraw-logo-title-outlined.svg');
  // The header and the Gallery show the whole outlined title logo, whose frame is the splash's
  // logo row. The reference is the title logo artwork: gbdraw-logo-title.png is its drawing at
  // 300 dpi, cropped to the ink, which starts at the mark's top left (13.106, 13.501); the
  // frame starts at (12.7, 13.1). All are drawn at 3 px per unit.
  await page.evaluate(async () => {
    const unit = 3;
    const loader = document.querySelector('#app-boot-splash .gbdraw-loader');
    const brand = loader.parentElement;
    // Zoom keeps the splash's own CSS sizes and crop.
    brand.style.zoom = String(109.2 * unit / loader.getBoundingClientRect().height);
    await brand.querySelector('img').decode();
    const outlined = Object.assign(document.createElement('img'), { src: './assets/gbdraw-logo-title-outlined.svg', id: 'outlined-logo' });
    outlined.style.height = `${109.2 * unit}px`;
    await outlined.decode();
    const { width, height } = brand.getBoundingClientRect();
    const frame = Object.assign(document.createElement('div'), { id: 'reference-logo' });
    Object.assign(frame.style, { position: 'relative', overflow: 'hidden', width: `${width}px`, height: `${height}px` });
    const title = Object.assign(document.createElement('img'), { src: './assets/gbdraw-logo-title.png' });
    await title.decode();
    Object.assign(title.style, {
      position: 'absolute', maxWidth: 'none', left: `${(13.106 - 12.7) * unit}px`, top: `${(13.501 - 13.1) * unit}px`,
      width: `${title.naturalWidth / (300 / 25.4) * unit}px`
    });
    frame.append(title);
    brand.after(outlined, frame);
  });
  const reference = await page.locator('#reference-logo').screenshot();
  for (const subject of ['#app-boot-splash .boot-brand', '#outlined-logo']) {
    const { inked, differing } = await compareInk(context, [await page.locator(subject).screenshot(), reference]);
    expect(inked, subject).toBeGreaterThan(50000);
    expect(differing / inked, subject).toBeLessThan(0.01);
  }
  await context.close();
});

test('the loader draws, holds, and erases the logo stroke in a 2.22 s loop', async ({ page }) => {
  const loader = await openBootSplash(page);
  await expect(loader).toBeVisible();
  const frame = (time) => loader.evaluate((element, time) => {
    const [animation] = element.getAnimations();
    animation.pause();
    animation.currentTime = time;
    return [...element.querySelectorAll('.gbdraw-loader-pen')]
      .map((pen) => getComputedStyle(pen).strokeDasharray.split(',').map((value) => parseFloat(value)));
  }, time);
  expect(await loader.evaluate((element) => element.getAnimations()
    .map((animation) => animation.effect.getTiming()))).toEqual([expect.objectContaining({ duration: 2220, iterations: Infinity })]);
  // [pen A, pen B] as `0 gap dash rest`: pen A covers 0-132.782 of the stroke, pen B
  // starts at 124.169, so halfway through the draw (344.523 / 2) pen B shows 48.093.
  expect(await frame(0)).toEqual([[0, 0, 0, 134], [0, 0, 0, 222]]);
  const half = await frame(450);
  expect(half[0]).toEqual([0, 0, 132.782, 134]);
  expect(half[1][2]).toBeCloseTo(48.093, 1);
  expect(await frame(1000)).toEqual([[0, 0, 132.782, 134], [0, 0, 220.354, 222]]);
  const erasing = await frame(1600);
  expect(erasing[0]).toEqual([0, 132.782, 0, 134]);
  expect(erasing[1][1]).toBeGreaterThan(0);
  expect(await frame(2100)).toEqual([[0, 132.782, 0, 134], [0, 220.354, 0, 222]]);
});

test('every Vue loading place shows the loader: black, white on the Generate button', async ({ page }) => {
  test.setTimeout(240_000);
  await openApp(page);
  const loaders = () => page.evaluate(() => [...document.querySelectorAll('#app .gbdraw-loader')]
    .filter((loader) => loader.checkVisibility())
    .map((loader) => ({
      place: loader.closest('button')
        ? loader.closest('button').getAttribute('aria-label') || loader.closest('button').textContent.trim()
        : loader.nextElementSibling?.textContent.trim(),
      color: getComputedStyle(loader).color,
      ariaHidden: loader.getAttribute('aria-hidden'),
      masks: [...loader.querySelectorAll('g[mask]')].map((group) => group.getAttribute('mask'))
    })));
  const set = (flags) => page.evaluate((flags) => { Object.assign(window.__GBDRAW_APP__, flags); }, flags);
  const black = 'rgb(0, 0, 0)';
  try {
    await set({ sessionSavePending: true, exampleSessionPending: true });
    await expect.poll(loaders).toEqual([
      expect.objectContaining({ place: 'Save Session', color: black, ariaHidden: 'true' }),
      expect.objectContaining({ place: 'Load example', color: black }),
      expect.objectContaining({ place: 'Open Gallery example', color: black })
    ]);
    await set({ sessionSavePending: false, exampleSessionPending: false, processing: true, generationCancelRequested: true });
    await expect.poll(loaders).toEqual([
      expect.objectContaining({ place: 'Generating Diagram...', color: black }),
      expect.objectContaining({ place: 'Canceling...', color: black }),
      // The Generate button is named by the state it shows (label in name).
      expect.objectContaining({ place: 'Canceling...', color: 'rgb(255, 255, 255)' })
    ]);
    // Each instance masks with its own ids.
    const masks = (await loaders()).flatMap((loader) => loader.masks);
    expect(new Set(masks).size).toBe(masks.length);
  } finally {
    await set({ sessionSavePending: false, exampleSessionPending: false, processing: false, generationCancelRequested: false });
  }
});
