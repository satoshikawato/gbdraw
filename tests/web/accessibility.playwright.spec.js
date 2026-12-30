// TR-10(a): every visible form control has an author-provided accessible name
// (placeholder text and state-dependent titles are not names).
// TR-10(b), PD-OI-057: every help tip is a keyboard- and tap-openable
// disclosure button outside <label>, described by its own text and referenced
// by the control it explains.
// TR-11: custom-stack rows keep the slot id and renderer readable.
// OV-30 (R12): every visible button has a stable author-provided name (an
// aria-label, aria-labelledby, or visible text), never a Phosphor glyph.
const { test, expect } = require('@playwright/test');
const { readFileSync } = require('node:fs');
const { join } = require('node:path');
const { openApp, reveal } = require('./helpers/app-lifecycle.cjs');
const { seeds, load, popup } = require('./helpers/mode-transition.cjs');
const { showDrawing } = require('./helpers/drawing-bar.cjs');
const { circularFileInput } = require('./helpers/circular-inputs.cjs');
const { addBlankLinearFiles } = require('./helpers/linear-inputs.cjs');

const genbank = readFileSync(join(__dirname, '../test_inputs/HmmtDNA.gbk'), 'utf8');
const depthTsv = ['reference_name\tposition\tdepth', 'NC_012920.1\t1\t10', 'NC_012920.1\t8000\t20', ''].join('\n');

const loadMode = async (page, mode) => {
  await openApp(page);
  // A new Session has one Circular drawing; the Linear drawing comes from the offer tab.
  if (mode === 'linear') await showDrawing(page, { kind: 'linear' });
  await page.evaluate(async ({ mode, genbank, depthTsv }) => {
    const app = window.__GBDRAW_APP__;
    const file = (text, name) => new File([text], name, { type: 'text/plain' });
    if (mode === 'linear') {
      app.setLinearInputType('gb');
      app.setLinearSeqPrimaryFile(0, 'gb', file(genbank, 'HmmtDNA.gbk'));
      app.setLinearDepthFile(app.linearSeqs[0], 0, file(depthTsv, 'sample.depth.tsv'));
    } else {
      app.setCircularDepthFile(0, file(depthTsv, 'sample.depth.tsv'));
    }
  }, { mode, genbank, depthTsv });
  if (mode === 'circular') {
    await circularFileInput(page, 'gb')
      .setInputFiles({ name: 'HmmtDNA.gbk', mimeType: 'text/plain', buffer: Buffer.from(genbank) });
    await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length),
      { timeout: 120_000 }).toBeGreaterThan(0);
  }
  const panelButton = page.locator(`button[aria-controls="${mode}-custom-track-slots-panel"]`);
  await reveal(panelButton);
  if (await panelButton.getAttribute('aria-expanded') !== 'true') await panelButton.click();
  const useStack = page.locator(`#${mode}-custom-track-slots-panel`).locator('..')
    .getByLabel('Use custom stack', { exact: true });
  if (!await useStack.isChecked()) await useStack.check();
  if (mode === 'linear') {
    // The Linear stack starts from Features only; Reset copies the simple
    // GC, skew, and Depth tracks into it so every row type is present.
    await page.evaluate(() => Object.assign(window.__GBDRAW_APP__.form, { show_gc: true, show_skew: true, show_depth: true }));
    page.once('dialog', (dialog) => dialog.accept());
    await useStack.locator('xpath=ancestor::div[1]').locator('button', { hasText: 'Reset' }).click();
  }
  await expect(page.locator(`[data-capture^="${mode}-track-slot-"]`).first()).toBeVisible();
  await page.evaluate(() => document.querySelectorAll('details').forEach((details) => { details.open = true; }));
  const annotations = page.locator('details').filter({ has: page.locator('summary[aria-label="Region Annotations"]') });
  await annotations.getByRole('button', { name: 'Add annotation set' }).click();
  await annotations.getByRole('button', { name: /Coordinates/ }).click();
};

// Returns the problems found among visible controls and help tips.
const auditPage = (page) => page.evaluate(() => {
  const CONTROLS = 'input:not([type="hidden"]):not([type="file"]), select, textarea';
  const visible = (element) => element.checkVisibility({ visibilityProperty: true, opacityProperty: false });
  const text = (value) => String(value || '').replace(/\s+/g, ' ').trim();
  const describe = (element) => text(element.outerHTML).slice(0, 180);
  const authorName = (element) => text((element.getAttribute('aria-labelledby') || '').split(/\s+/)
    .filter(Boolean).map((id) => document.getElementById(id)?.textContent || '').join(' '))
    || text(element.getAttribute('aria-label'))
    || text(Array.from(element.labels || []).map((label) => label.textContent).join(' '));
  const controls = Array.from(document.querySelectorAll(CONTROLS)).filter(visible);
  const unnamed = controls.filter((element) => !authorName(element)).map(describe);
  const visibleTips = Array.from(document.querySelectorAll('.help-tip')).filter(visible);
  const tips = [];
  for (const tip of visibleTips) {
    const button = tip.querySelector(':scope > button');
    const descriptionId = button?.getAttribute('aria-describedby') || '';
    const description = descriptionId ? document.getElementById(descriptionId) : null;
    const problems = [];
    if (!button || button.disabled || button.tabIndex < 0) problems.push('not focusable');
    if (!text(description?.textContent)) problems.push('no description');
    // The description is referenced, not read in place: the text around the
    // tip stays its visible label.
    if (description && !description.hidden) problems.push('description is in the reading order');
    if (description && tip.contains(description)) problems.push('description inside the tip wrapper');
    if (tip.closest('label')) problems.push('inside label');
    // A timing clock's line holds its wrapper (`data-timing-clock`).
    const line = tip.parentElement.matches('[data-timing-clock]') ? tip.parentElement.parentElement : tip.parentElement;
    // A tip needs the thing it explains on its line: a bare question mark on a
    // line of its own explains nothing.
    if (line.children.length === 1 && !text(line.textContent)) problems.push('alone on its line');
    if (tip.parentElement.closest('button, [role="button"]:not(summary)')) problems.push('inside a button');
    // A heading or summary computes its name from content, so one that holds a
    // tip keeps its visible name only through aria-label.
    const named = tip.parentElement.closest('summary, h1, h2, h3, h4, h5, h6');
    if (named && !text(named.getAttribute('aria-label'))) problems.push('changes a heading or summary name');
    // The nearest ancestor holding another interactive element is the tip's
    // field; when that field holds exactly one form control, the control is
    // the one the tip explains. In a field caption other tips are not the
    // field: a caption with a timing clock and a label help tip leads to the
    // control both explain. The tips of a section heading or summary explain
    // their section.
    const fieldCaption = !line.closest('summary, h1, h2, h3, h4, h5, h6');
    const others = (element) => Array.from(element.querySelectorAll(`${CONTROLS}, button`))
      .filter((candidate) => candidate !== button && visible(candidate)
        && !(fieldCaption && candidate.matches('.help-tip > button')));
    let field = tip.parentElement;
    while (field && others(field).length === 0) field = field.parentElement;
    const interactive = field ? others(field) : [];
    const fieldControls = interactive.filter((element) => element.matches(CONTROLS));
    if (descriptionId && fieldControls.length === 1 && interactive.length === 1
      && !(fieldControls[0].getAttribute('aria-describedby') || '').split(/\s+/).includes(descriptionId)) {
      problems.push(`control does not reference the tip: ${describe(fieldControls[0])}`);
    }
    if (problems.length) tips.push({ tip: text(description?.textContent || tip.textContent).slice(0, 80), problems });
  }
  const ids = Array.from(document.querySelectorAll('[id]'), (element) => element.id);
  const duplicateIds = [...new Set(ids.filter((id, index) => ids.indexOf(id) !== index))];
  const danglingDescriptions = Array.from(document.querySelectorAll('[aria-describedby]'))
    .filter(visible)
    .flatMap((element) => element.getAttribute('aria-describedby').split(/\s+/).filter(Boolean)
      .filter((id) => !document.getElementById(id)).map((id) => `${id} <- ${describe(element)}`));
  const counts = { controls: controls.length, tips: visibleTips.length };
  return { counts, unnamed, tips, duplicateIds, danglingDescriptions };
});

const PRIVATE_USE = /[\uE000-\uF8FF]/;

// Visible buttons whose name is not author-provided or holds an icon glyph.
// The page's own computation skips aria-hidden subtrees; the browser's name,
// read from the aria snapshot, is checked for glyphs and empty buttons too.
const auditButtons = async (page) => {
  const inPage = await page.evaluate(() => {
    const visible = (element) => element.checkVisibility({ visibilityProperty: true, opacityProperty: false });
    const text = (value) => String(value || '').replace(/\s+/g, ' ').trim();
    const content = (node) => {
      if (node.nodeType === Node.TEXT_NODE) return node.textContent;
      if (node.nodeType !== Node.ELEMENT_NODE || node.getAttribute('aria-hidden') === 'true') return '';
      return Array.from(node.childNodes, content).join(' ');
    };
    const authorName = (element) => text((element.getAttribute('aria-labelledby') || '').split(/\s+/)
      .filter(Boolean).map((id) => content(document.getElementById(id) || document.createTextNode(''))).join(' '))
      || text(element.getAttribute('aria-label'))
      || text(content(element));
    const buttons = Array.from(document.querySelectorAll('button, [role="button"]')).filter(visible);
    const names = new Map(buttons.map((button) => [button, authorName(button)]));
    const problems = [];
    for (const [button, name] of names) {
      const html = text(button.outerHTML).slice(0, 160);
      if (!name) problems.push(`no author-provided name (title only or empty): ${html}`);
      else if (/[\uE000-\uF8FF]/.test(name)) problems.push(`private-use glyph in name "${name}": ${html}`);
    }
    return { count: buttons.length, problems };
  });
  const snapshot = await page.locator('body').ariaSnapshot();
  const browser = snapshot.split('\n').flatMap((line) => {
    const match = line.match(/^\s*- button(?: "((?:[^"\\]|\\.)*)")?/);
    if (!match) return [];
    if (!match[1]) return [`browser reports an unnamed button: ${line.trim()}`];
    return PRIVATE_USE.test(match[1]) ? [`browser name holds a private-use glyph: ${line.trim()}`] : [];
  });
  return { count: inPage.count, problems: [...inPage.problems, ...browser] };
};

// A name must not depend on state: toggle every aria-expanded/aria-pressed
// button once and compare its name.
const auditStateNames = async (page) => {
  const stamped = await page.evaluate(() => {
    const visible = (element) => element.checkVisibility({ visibilityProperty: true, opacityProperty: false });
    const buttons = Array.from(document.querySelectorAll('button[aria-expanded], button[aria-pressed]'))
      .filter((button) => visible(button) && !button.disabled && !button.closest('.help-tip'));
    buttons.forEach((button, index) => button.setAttribute('data-name-probe', String(index)));
    return buttons.length;
  });
  const changed = [];
  for (let index = 0; index < stamped; index += 1) {
    const button = page.locator(`[data-name-probe="${index}"]`);
    if (await button.count() !== 1 || !await button.isVisible()) continue;
    const read = () => button.evaluate((element) => element.getAttribute('aria-label')
      || element.textContent.replace(/\s+/g, ' ').trim());
    const before = await read();
    await button.click({ timeout: 5_000 }).catch(() => {});
    if (await button.count() === 1) {
      const after = await read();
      if (after !== before) changed.push(`${before} -> ${after}`);
      await button.click({ timeout: 5_000 }).catch(() => {});
    }
  }
  return changed;
};

for (const mode of ['circular', 'linear']) {
  test(`${mode} custom stack and Advanced buttons have stable names without icon glyphs`, async ({ page }) => {
    test.setTimeout(240_000);
    await page.setViewportSize({ width: 1280, height: 900 });
    await loadMode(page, mode);
    const audit = await auditButtons(page);
    expect(audit.count).toBeGreaterThan(40);
    expect(audit.problems, 'buttons without a stable author-provided name').toEqual([]);
    // loadMode opens every disclosure, so the audit above covered the open Row
    // actions menus: a row's Axis moves are items named by their text inside
    // the row's group (Owner decision 2026-10-18).
    const move = mode === 'circular' ? 'Move outside Axis' : 'Move above Axis';
    const row = page.locator(`[data-capture^="${mode}-track-slot-"]:visible`).first();
    await expect(row.locator('.track-slot-row-menu').getByRole('button', { name: move, exact: true })).toBeVisible();
    expect(await auditStateNames(page), 'button names that change with state').toEqual([]);
  });

  test(`${mode} Result, drawer tabs, and feature popup buttons have stable names`, async ({ browser }) => {
    test.setTimeout(300_000);
    const page = await load(browser, mode === 'circular' ? seeds.circular : seeds.linear);
    try {
      await popup(page);
      const problems = [];
      const record = async (label) => {
        const audit = await auditButtons(page);
        expect(audit.count, `${label} buttons`).toBeGreaterThan(5);
        problems.push(...audit.problems.map((problem) => `${label}: ${problem}`));
      };
      await record('page with drawer and popup');
      for (const tab of ['Details', 'Qualifiers', 'Sequence', 'Edit']) {
        const button = page.locator('.feature-popup').getByRole('button', { name: tab, exact: true });
        if (await button.count()) { await button.click(); await record(`popup ${tab}`); }
      }
      for (const tab of ['Legend', 'Similarity groups', 'Features']) {
        const button = page.locator('.right-drawer').getByRole('button', { name: tab, exact: true });
        if (await button.isEnabled()) { await button.click(); await record(`drawer ${tab}`); }
      }
      expect(problems, 'buttons without a stable author-provided name').toEqual([]);
      expect(await auditStateNames(page), 'button names that change with state').toEqual([]);
    } finally { await page.context().close(); }
  });
}

// A Linear File card's header line is a native disclosure: its name is the same
// folded and open, and the move buttons on it keep their own names (R12).
test('linear File card header lines keep their names folded and open', async ({ page }) => {
  test.setTimeout(240_000);
  await page.setViewportSize({ width: 1280, height: 900 });
  await loadMode(page, 'linear');
  await addBlankLinearFiles(page, 1);
  const folds = page.locator('[data-linear-source-fold]');
  const names = () => folds.locator(':scope > summary')
    .evaluateAll((headers) => headers.map((header) => header.getAttribute('aria-label')));
  await expect.poll(names).toEqual(['File 1: HmmtDNA.gbk', 'File 2: No file']);
  await reveal(folds.first().locator(':scope > summary'));
  await folds.first().locator(':scope > summary').click();
  await expect(folds.first()).toHaveJSProperty('open', false);
  await expect(folds.last()).toHaveJSProperty('open', true);
  expect(await names()).toEqual(['File 1: HmmtDNA.gbk', 'File 2: No file']);
  const audit = await auditButtons(page);
  expect(audit.problems, 'buttons without a stable author-provided name').toEqual([]);
  await expect(page.getByRole('button', { name: 'Move File 1 down', exact: true })).toBeVisible();
  expect(await auditStateNames(page), 'button names that change with state').toEqual([]);
  expect((await auditPage(page)).danglingDescriptions, 'aria-describedby without a target').toEqual([]);
});

// Each Legend editor row names its caption field and its icon buttons by its
// caption, so two rows never share a name (R12, gui-fix UI-04).
test('Legend editor rows name their controls by the row caption', async ({ browser }) => {
  test.setTimeout(300_000);
  const page = await load(browser, seeds.circular);
  try {
    await page.locator('.drawer-toggle').click();
    await page.evaluate(() => window.__GBDRAW_APP__.openRightDrawerTab('legend'));
    const drawer = page.locator('.right-drawer');
    const captions = (await page.evaluate(() => window.__GBDRAW_APP__.legendEntries.map((entry) => entry.caption))).slice(0, 2);
    expect(captions).toHaveLength(2);
    const controls = [
      ['textbox', (caption) => `Legend entry ${caption} name`],
      ['button', (caption) => `Reorder ${caption}`],
      ['button', (caption) => `Stroke options for ${caption}`],
      ['button', (caption) => `Remove ${caption}`]
    ];
    for (const [role, nameOf] of controls) {
      const names = captions.map(nameOf);
      expect(new Set(names).size, names.join(' / ')).toBe(2);
      for (const name of names) await expect(drawer.getByRole(role, { name, exact: true })).toHaveCount(1);
    }
    // The controls inside Stroke options carry the caption too.
    for (const caption of captions) {
      await drawer.getByRole('button', { name: `Stroke options for ${caption}`, exact: true }).click();
    }
    const strokeControls = [
      ['combobox', (caption) => `Legend stroke color for ${caption} mode`],
      ['spinbutton', (caption) => `Legend stroke width for ${caption}`],
      ['button', (caption) => `Reset stroke of ${caption} to default`]
    ];
    for (const [role, nameOf] of strokeControls) {
      const names = captions.map(nameOf);
      expect(new Set(names).size, names.join(' / ')).toBe(2);
      for (const name of names) await expect(drawer.getByRole(role, { name, exact: true })).toHaveCount(1);
    }
    for (const caption of captions) {
      await expect(drawer.getByLabel(`Legend stroke color for ${caption}`, { exact: true })).toHaveCount(1);
    }
    // The grip reorders by keyboard: Down arrow moves the row one place in one
    // History step and keeps focus on its grip.
    const undoCount = () => page.evaluate(() => window.__GBDRAW_HISTORY__.getUndoCount());
    const before = await undoCount();
    await drawer.getByRole('button', { name: `Reorder ${captions[0]}`, exact: true }).focus();
    await page.keyboard.press('ArrowDown');
    await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.legendEntries.slice(0, 2).map((entry) => entry.caption)))
      .toEqual([captions[1], captions[0]]);
    expect(await undoCount()).toBe(before + 1);
    await expect(drawer.getByRole('button', { name: `Reorder ${captions[0]}`, exact: true })).toBeFocused();
  } finally { await page.context().close(); }
});

for (const mode of ['circular', 'linear']) {
  test(`${mode} controls have names and every help tip is a reachable disclosure`, async ({ page }) => {
    test.setTimeout(240_000);
    await page.setViewportSize({ width: 1280, height: 900 });
    await loadMode(page, mode);
    const audit = await auditPage(page);
    expect(audit.counts.controls).toBeGreaterThan(80);
    expect(audit.counts.tips).toBeGreaterThan(70);
    expect.soft(audit.unnamed, 'controls without an author-provided name').toEqual([]);
    expect.soft(audit.tips, 'help tips that are not reachable disclosures').toEqual([]);
    expect.soft(audit.duplicateIds, 'duplicate ids').toEqual([]);
    expect(audit.danglingDescriptions, 'aria-describedby without a target').toEqual([]);

    const enable = page.locator(`[data-capture^="${mode}-track-slot-"] input[type="checkbox"]`).first();
    const name = await enable.evaluate((element) => element.getAttribute('aria-label'));
    await enable.click();
    await expect(enable).toHaveAccessibleName(name);
    await enable.click();
    await expect(enable).toHaveAccessibleName(name);
  });
}

const windowTip = async (page) => {
  const section = page.locator('details').filter({ has: page.locator('summary[aria-label="Dinucleotide content/skew"]') });
  if (await section.getAttribute('open') === null) await section.locator(':scope > summary').press('Enter');
  const input = section.getByRole('spinbutton', { name: 'Window', exact: true });
  // The field references its label help tip and its timing clock.
  const descriptionIds = (await input.getAttribute('aria-describedby', { timeout: 30_000 }) || '').split(/\s+/).filter(Boolean);
  expect(descriptionIds.length).toBeGreaterThan(0);
  const labelTips = descriptionIds.map((id) => `:not([data-timing-clock]) > .help-tip > button[aria-describedby="${id}"]`);
  return { section, input, button: page.locator(labelTips.join(', ')) };
};

// A file zone hides its label until a file is chosen, so its help tip sits
// beside the zone, and the zone (the control) references the tip text.
test('Colors file zones show their help tip beside the button and reference its text', async ({ page }) => {
  test.setTimeout(180_000);
  await openApp(page);
  const section = page.locator('details').filter({ has: page.locator('summary[aria-label="Colors"]') });
  if (await section.getAttribute('open') === null) await section.locator(':scope > summary').press('Enter');
  for (const name of ['Default colors file', 'Specific rules file']) {
    const group = section.getByRole('group', { name: `${name} selection`, exact: true });
    await reveal(group);
    const zone = group.getByRole('button', { name: `Choose ${name}`, exact: true });
    await expect(zone).toBeVisible();
    const tip = group.locator('.help-tip > button');
    await expect(tip, `${name} help tip inside the uploader group`).toHaveCount(1);
    const descriptionId = await tip.getAttribute('aria-describedby');
    expect(descriptionId).toBeTruthy();
    await expect(zone).toHaveAttribute('aria-describedby', descriptionId);
    const zoneBox = await zone.boundingBox();
    const tipBox = await tip.boundingBox();
    expect(tipBox.x, `${name} help tip right of the zone`).toBeGreaterThanOrEqual(zoneBox.x + zoneBox.width - 1);
    expect(tipBox.y + tipBox.height / 2).toBeGreaterThan(zoneBox.y);
    expect(tipBox.y + tipBox.height / 2).toBeLessThan(zoneBox.y + zoneBox.height);
  }
});

test('help tips open from the keyboard and on hover, and Escape closes them', async ({ page }) => {
  test.setTimeout(180_000);
  await openApp(page);
  const { section, input, button } = await windowTip(page);
  const tooltip = page.locator('[role="tooltip"]:not(.feature-hover-summary)');
  // The visible label text stays exactly the label; the tip text is only a
  // referenced description.
  await expect(section.getByText('Window', { exact: true })).toHaveCount(1);
  await expect(input).toHaveAccessibleDescription(/Window size for GC content\/skew/);
  await expect(button).toHaveAccessibleName('Help: Window');
  await expect(button).toHaveAccessibleDescription(/Window size for GC content\/skew/);
  await input.focus();
  await page.keyboard.press('Shift+Tab');
  await expect(button).toBeFocused();
  await expect(button).toHaveAttribute('aria-expanded', 'true');
  await expect(tooltip).toContainText('Window size for GC content/skew');
  await page.keyboard.press('Escape');
  await expect(tooltip).toHaveCount(0);
  await expect(button).toHaveAttribute('aria-expanded', 'false');
  await page.keyboard.press('Enter');
  await expect(tooltip).toContainText('Window size for GC content/skew');
  await page.keyboard.press('Enter');
  await expect(tooltip).toHaveCount(0);
  await page.keyboard.press('Tab');
  await expect(input).toBeFocused();
  await button.hover();
  await expect(tooltip).toBeVisible();
  await page.mouse.move(0, 0);
  await expect(tooltip).toHaveCount(0);
});

test.describe('390 px touch', () => {
  test.use({ viewport: { width: 390, height: 844 }, hasTouch: true, isMobile: true });

  test('a tap opens and closes a help tip without horizontal page scroll', async ({ page }) => {
    test.setTimeout(180_000);
    await openApp(page);
    const { button } = await windowTip(page);
    const tooltip = page.locator('[role="tooltip"]:not(.feature-hover-summary)');
    await button.tap();
    await expect(tooltip).toBeVisible();
    await expect(tooltip).toContainText('Window size for GC content/skew');
    const box = await tooltip.boundingBox();
    expect(box.x).toBeGreaterThanOrEqual(0);
    expect(box.x + box.width).toBeLessThanOrEqual(390);
    await button.tap();
    await expect(tooltip).toHaveCount(0);
    await button.tap();
    await expect(tooltip).toBeVisible();
    await page.touchscreen.tap(5, 5);
    await expect(tooltip).toHaveCount(0);
    expect(await page.evaluate(() => document.documentElement.scrollWidth)).toBeLessThanOrEqual(390);
  });
});

for (const width of [390, 1280, 1920]) {
  for (const mode of ['circular', 'linear']) {
    test(`${mode} stack rows keep slot id and renderer readable at ${width} px`, async ({ page }) => {
      test.setTimeout(240_000);
      await page.setViewportSize({ width, height: 900 });
      await loadMode(page, mode);
      const rows = await page.locator(`[data-capture^="${mode}-track-slot-"]`).evaluateAll((elements) => (
        elements.map((row) => {
          const rect = (element) => element.getBoundingClientRect();
          const [id, renderer] = [row.querySelector('input:not([type="checkbox"])'), row.querySelector('select')];
          const rowBox = rect(row);
          return {
            slot: row.dataset.capture,
            id: Math.round(rect(id).width),
            renderer: Math.round(rect(renderer).width),
            buttons: Array.from(row.querySelector('.track-slot-row-actions')?.querySelectorAll('button') || [])
              .filter((button) => rect(button).left < rowBox.left || rect(button).right > rowBox.right + 0.5).length
          };
        })
      ));
      expect(rows.length).toBeGreaterThan(2);
      for (const row of rows) {
        expect(row.id, `${row.slot} slot id width`).toBeGreaterThanOrEqual(96);
        expect(row.renderer, `${row.slot} renderer width`).toBeGreaterThanOrEqual(96);
        expect(row.buttons, `${row.slot} clipped action buttons`).toBe(0);
      }
      await expect(page.locator(`[data-capture^="${mode}-track-slot-"] .track-slot-row-actions`))
        .toHaveCount(rows.length);
      expect(await page.evaluate(() => document.documentElement.scrollWidth)).toBeLessThanOrEqual(width);
    });
  }
}

// The author-provided accessible name, as auditButtons and auditPage read it.
const NAME_OF = (element) => {
  const text = (value) => String(value || '').replace(/\s+/g, ' ').trim();
  const content = (node) => {
    if (node.nodeType === Node.TEXT_NODE) return node.textContent;
    if (node.nodeType !== Node.ELEMENT_NODE || node.getAttribute('aria-hidden') === 'true') return '';
    return Array.from(node.childNodes, content).join(' ');
  };
  return text((element.getAttribute('aria-labelledby') || '').split(/\s+/).filter(Boolean)
    .map((id) => content(document.getElementById(id) || document.createTextNode(''))).join(' '))
    || text(element.getAttribute('aria-label'))
    || text(Array.from(element.labels || []).map((label) => content(label)).join(' '))
    || (element.matches('button, [role="button"], summary') ? text(content(element)) : '');
};

// UI-04, TK-16 (R12): a stack row's controls and help tips carry the slot id,
// so no two controls in one Custom Track Slots panel share a name, and every
// help tip on the page is named after the label it explains. A timing clock
// (`SettingNote`, marked `data-timing-clock`; PD-OI-037 rev 3) is a help tip
// of another kind: it is named "Applies on Generate" and describes its note. loadMode opens
// every <details>, so every Row actions menu is open here: an item is named
// within its menu, and the menu (its toggle and its group) names the row.
for (const mode of ['circular', 'linear']) {
  test(`${mode} Custom Track Slots names are unique and help tips name their labels`, async ({ page }) => {
    test.setTimeout(240_000);
    await page.setViewportSize({ width: 1280, height: 900 });
    await loadMode(page, mode);
    const names = await page.evaluate(({ mode, nameOf }) => {
      const name = new Function(`return (${nameOf})`)();
      const visible = (element) => element.checkVisibility({ visibilityProperty: true, opacityProperty: false });
      const panel = document.getElementById(`${mode}-custom-track-slots-panel`);
      // An item of an open Row actions menu is met inside that menu, so its
      // name counts with the menu's own name, which must name the row.
      const inContext = (element) => {
        const menu = element.closest('.action-menu');
        return menu && element !== menu.querySelector(':scope > summary') ? `${name(menu)} > ${name(element)}` : name(element);
      };
      const controls = Array.from(panel?.querySelectorAll('input:not([type="file"]), select, textarea, button, summary') || [])
        .filter(visible).map(inContext);
      const tips = Array.from(document.querySelectorAll('.help-tip > button'))
        .filter((button) => visible(button) && !button.closest('[data-timing-clock]')).map(name);
      const clocks = Array.from(document.querySelectorAll('[data-timing-clock] .help-tip > button')).filter(visible)
        .map((button) => ({
          name: name(button),
          description: (button.getAttribute('aria-describedby') || '').split(/\s+/).filter(Boolean)
            .map((id) => document.getElementById(id)?.textContent.trim() || '').join(' ').trim()
        }));
      return { controls, tips, clocks };
    }, { mode, nameOf: NAME_OF.toString() });
    expect(names.controls.length).toBeGreaterThan(30);
    const repeated = names.controls.filter((name, index) => names.controls.indexOf(name) !== index);
    expect([...new Set(repeated)], 'names repeated inside one Custom Track Slots panel').toEqual([]);
    expect(names.tips.length).toBeGreaterThan(60);
    expect(names.tips.filter((name) => !/^Help: \S/.test(name)), 'help tips not named after a label').toEqual([]);
    expect(names.clocks.length, 'the open sections show timing clocks').toBeGreaterThan(0);
    expect(names.clocks.filter((clock) => clock.name !== 'Applies on Generate' || !clock.description),
      'timing clocks not named Applies on Generate or without their note').toEqual([]);
    await expect(page.getByRole('button', { name: 'Help: Window', exact: true })).toHaveCount(1);
  });
}

// R12 for the Extend to select of an Overlay annotation row (to_slot): its
// name is its visible label with the slot id, and its help tip is a reachable
// disclosure that the select references.
for (const mode of ['circular', 'linear']) {
  test(`${mode} Overlay annotation row names its Extend to select and help tip`, async ({ page }) => {
    test.setTimeout(240_000);
    await page.setViewportSize({ width: 1280, height: 900 });
    await loadMode(page, mode);
    await page.evaluate(async (diagramMode) => {
      const app = window.__GBDRAW_APP__;
      const slots = app.adv[`${diagramMode}_track_slots`];
      slots.push({ id: 'regions', renderer: 'annotations', enabled: true, side: 'overlay', z: -1,
        params: { set_id: app.annotationSets[0].id, anchor_slot: 'features', layer: 'underlay' },
        ...(diagramMode === 'circular'
          ? { width: null, radius: null, inner_gap_px: null, outer_gap_px: null }
          : { height: '', spacing: '' }) });
      await window.Vue.nextTick();
    }, mode);
    const Mode = mode === 'circular' ? 'Circular' : 'Linear';
    const select = page.getByRole('combobox', { name: `${Mode} track slot regions Extend to`, exact: true });
    await expect(select).toHaveCount(1);
    await expect(select).toBeVisible();
    await expect(select).toHaveAccessibleDescription(/Stretch the overlay from its anchor to this slot/);
    // The select's cell: the select sits in its own width box (.hint-width-field) under the cell's caption.
    const field = select.locator('xpath=ancestor::div[contains(concat(" ", @class, " "), " track-slot-field ")][1]');
    await expect(field.locator('.track-slot-field-label')).toHaveText(/^\s*Extend to/);
    await expect(field.getByRole('button', { name: /^Help: .*Extend to$/ })).toHaveCount(1);
    const audit = await auditPage(page);
    expect(audit.unnamed, 'controls without an author-provided name').toEqual([]);
    expect(audit.tips, 'help tips that are not reachable disclosures').toEqual([]);
    expect(audit.duplicateIds, 'duplicate ids').toEqual([]);
    expect(audit.danglingDescriptions, 'aria-describedby without a target').toEqual([]);
  });
}

// R12 for the Annotation lane field of an annotation's style row (OV-4511): a
// <label> shows its caption beside the field, as Line color does, and the
// field's name is that caption. Its placeholder Auto is a value, not a name;
// its help tip stays outside the <label> and describes the field, which a
// Highlight disables.
test('the Annotation lane field shows its caption and is named by it', async ({ page }) => {
  test.setTimeout(240_000);
  await page.setViewportSize({ width: 1280, height: 900 });
  await loadMode(page, 'circular');
  const style = page.locator('[data-annotation-style]').first();
  // loadMode adds the annotation after it opens every <details>, so its style row is still folded.
  if (!await style.evaluate((details) => details.open)) await style.locator(':scope > summary').click();
  const field = style.getByRole('spinbutton', { name: 'Annotation lane', exact: true });
  await expect(field).toBeVisible();
  expect(await field.evaluate((input) => [...input.labels].map((label) => label.innerText.trim()))).toEqual(['Annotation lane']);
  await expect(field).toHaveAttribute('placeholder', 'Auto');
  await expect(field).toHaveAccessibleDescription(/^Collision-avoidance row for Line, Bracket, and Band\./);
  await expect(style.locator('label .help-tip')).toHaveCount(0);
  await style.getByRole('combobox', { name: 'Annotation mark', exact: true }).selectOption('highlight');
  await expect(field).toBeDisabled();
  await expect(field.locator('xpath=ancestor::label[1]')).toBeVisible();
});

// A slot id is text the user types: the draft may hold one twice while Generate refuses it. Each Linear custom-stack
// row's "h" caption still names that row's own Height field, so its click focuses that field.
test('a Linear custom-stack row Height caption focuses its own field when two rows share a slot id', async ({ page }) => {
  test.setTimeout(240_000);
  await page.setViewportSize({ width: 1280, height: 900 });
  await loadMode(page, 'linear');
  const rows = page.locator('#linear-custom-track-slots-panel [role="group"]')
    .filter({ has: page.locator('input[aria-label^="Linear track slot id "]') });
  const ids = rows.locator('input[aria-label^="Linear track slot id "]');
  const shared = await ids.nth(0).inputValue();
  await ids.nth(1).fill(shared);
  await expect(ids.nth(1)).toHaveValue(shared);
  for (const index of [0, 1]) {
    const caption = rows.nth(index).locator('.track-slot-field-label label', { hasText: /^h$/ });
    await caption.click();
    await expect(rows.nth(index).getByRole('textbox', { name: `Linear track slot ${shared} Height`, exact: true }),
      `row ${index + 1}: its "h" caption focuses its own Height`).toBeFocused();
  }
});

// Each track slot row's field captions name that row's own field (a `:for` built from the row's editor key, never from
// its slot id): with two rows of one renderer that share one slot id, a click on a caption in either row focuses the
// field of its row, in both modes and for the Circular track index, whose caption its component writes. The second
// row of each pair holds manual geometry values, so its Auto notes are not shown and its fields name none of them
// (OV-4846).
test('a track slot row caption focuses its own row field when two rows share a renderer and a slot id', async ({ page }) => {
  test.setTimeout(240_000);
  await page.setViewportSize({ width: 1280, height: 900 });
  for (const mode of ['linear', 'circular']) {
    await loadMode(page, mode);
    await page.evaluate(async (diagramMode) => {
      const app = window.__GBDRAW_APP__;
      const geometry = (manual) => (diagramMode === 'circular'
        ? { width: manual ? { value: '20', unit: 'px' } : null, radius: manual ? { value: '0.5', unit: 'factor' } : null, inner_gap_px: manual ? 2 : null, outer_gap_px: manual ? 3 : null }
        : { height: manual ? '30' : '', spacing: manual ? '4' : '' });
      const pair = (id, renderer, params) => [false, true].map((manual) => ({ id, renderer, enabled: true, params, ...geometry(manual),
        ...(renderer === 'annotations' ? { side: 'overlay', z: -1 } : {}) }));
      app.adv[`${diagramMode}_track_slots`].push(
        ...pair('shared-regions', 'annotations', { set_id: app.annotationSets[0].id, anchor_slot: 'features', layer: 'underlay' }),
        ...(diagramMode === 'circular' ? pair('shared-depth', 'depth', { track_index: 0 }) : []));
      await window.Vue.nextTick();
      document.querySelectorAll('details').forEach((details) => { details.open = true; });
      await window.Vue.nextTick();
    }, mode);
    const Mode = mode === 'circular' ? 'Circular' : 'Linear';
    const rowsWith = (name) => page.locator(`#${mode}-custom-track-slots-panel [role="group"]`)
      .filter({ has: page.getByRole('spinbutton', { name, exact: true }) });
    const pairs = [
      { name: `${Mode} track slot shared-regions Lane gap`, caption: 'lane gap' },
      ...(mode === 'circular' ? [{ name: 'Depth track index shared-depth', caption: 'track index' }] : []),
    ];
    for (const { name, caption } of pairs) {
      const rows = rowsWith(name);
      await expect(rows).toHaveCount(2);
      for (const index of [0, 1]) {
        const field = rows.nth(index).getByRole('spinbutton', { name, exact: true });
        const cell = field.locator('xpath=ancestor::div[contains(concat(" ", normalize-space(@class), " "), " track-slot-field ")][1]');
        await cell.locator('.track-slot-field-label label', { hasText: new RegExp(`^${caption}$`) }).click();
        await expect(field, `${mode} row ${index + 1}: the ${caption} caption focuses its own row's field`).toBeFocused();
      }
    }
    expect((await auditPage(page)).danglingDescriptions, `${mode}: aria-describedby without a target`).toEqual([]);
  }
});

// R12 for the whole region annotation editor (OV-4565): every control shows a
// caption, and its accessible name holds that caption. The caption comes from a
// <label> or from aria-labelledby to text drawn on screen; an aria-label, a
// placeholder, or a screen-reader-only (.sr-only) text alone is no caption. The
// editor holds two records (so each row has its Target record select), a set,
// a Coordinates, a Feature, and a gradient annotation, with every style row open.
const captionProblems = (root) => root.evaluate((editor) => {
  const visible = (element) => element.checkVisibility({ visibilityProperty: true, opacityProperty: false });
  const text = (value) => String(value || '').replace(/\s+/g, ' ').trim();
  const CONTROLS = 'input:not([type="hidden"]):not([type="file"]), select, textarea';
  const SKIPPED = `${CONTROLS}, option, [aria-hidden="true"]`;
  // Drawn on screen: visible, a box wider and taller than 1 px, and not clipped
  // away (.sr-only keeps a 1 px box with clip: rect(0 0 0 0)).
  const drawn = (element) => {
    const style = getComputedStyle(element);
    const box = element.getBoundingClientRect();
    return visible(element) && box.width > 1 && box.height > 1
      && (style.clip === 'auto' || style.clip === '') && style.clipPath === 'none';
  };
  // A caption's own text: the text it draws on screen, without the controls a <label> wraps (a select's options
  // are not its caption) and without what it hides from assistive technology (a field's hidden width copy,
  // app/field-hint.js).
  const ownText = (caption) => {
    const walker = document.createTreeWalker(caption, NodeFilter.SHOW_TEXT);
    const parts = [];
    for (let node = walker.nextNode(); node; node = walker.nextNode()) {
      if (!text(node.textContent) || node.parentElement.closest(SKIPPED)) continue;
      let shown = true;
      for (let element = node.parentElement; shown; element = element.parentElement) {
        shown = drawn(element);
        if (element === caption) break;
      }
      if (shown) parts.push(node.textContent);
    }
    return text(parts.join(' '));
  };
  return Array.from(editor.querySelectorAll(CONTROLS)).filter(visible).map((control, index) => {
    control.setAttribute('data-caption-probe', String(index));
    const captions = [
      ...Array.from(control.labels || []),
      ...(control.getAttribute('aria-labelledby') || '').split(/\s+/).filter(Boolean)
        .map((id) => document.getElementById(id)).filter((element) => element && element !== control),
    ].map(ownText).filter(Boolean);
    return { index, captions, html: text(control.outerHTML).slice(0, 160) };
  });
});

test('every region annotation editor control shows a caption that its name holds', async ({ page }) => {
  test.setTimeout(240_000);
  await page.setViewportSize({ width: 1280, height: 900 });
  await openApp(page);
  await circularFileInput(page, 'gb').setInputFiles(join(__dirname, '../fixtures/web_batch_two_records.gb'));
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length), { timeout: 120_000 }).toBe(2);
  const editor = page.locator('details').filter({ has: page.locator('summary[aria-label="Region Annotations"]') });
  await page.evaluate(() => document.querySelectorAll('details').forEach((details) => { details.open = true; }));
  await editor.getByRole('button', { name: 'Add annotation set' }).click();
  await editor.getByRole('button', { name: /Coordinates/ }).click();
  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const set = app.annotationSets[0];
    app.addCoordinateAnnotation(set);
    app.addCoordinateAnnotation(set);
    app.setAnnotationTargetKind(set, set.annotations[1], 'featureSpan');
    app.setAnnotationStyle(set, set.annotations[2], 'gradient', { startColor: '#ff0000', endColor: '#0000ff' });
  });
  await expect(editor.locator('[data-annotation-row]')).toHaveCount(3);
  await expect(editor.locator('[data-annotation-gradient="start"]')).toBeVisible();
  await expect(editor.getByRole('combobox', { name: /^Target record/ })).toHaveCount(3);
  await page.evaluate(() => document.querySelectorAll('[data-annotation-style]').forEach((details) => { details.open = true; }));
  const controls = await captionProblems(editor);
  // Set id, legend label, and per annotation at least its name, place, color, kind, target record, mark, label, lane,
  // line color, and hatch.
  expect(controls.length).toBeGreaterThanOrEqual(2 + 3 * 10);
  const problems = [];
  for (const { index, captions, html } of controls) {
    if (!captions.length) { problems.push(`no visible caption: ${html}`); continue; }
    const name = /^- \S+ "((?:[^"\\]|\\.)*)"/.exec(await editor.locator(`[data-caption-probe="${index}"]`).ariaSnapshot())?.[1] || '';
    const fold = (value) => value.replace(/\s+/g, ' ').trim().toLowerCase();
    if (!captions.some((caption) => fold(name).includes(fold(caption)))) problems.push(`name "${name}" lacks caption "${captions.join(' / ')}": ${html}`);
  }
  expect(problems).toEqual([]);
});

// UI-12 (Owner decision 2026-10-07): Generate Diagram is the last stop of the
// settings panel in Tab order, and the bar stays fixed at the bottom, in the
// stacked settings, in the icon rail with a docked section, and in the rail alone.
test('the Generate bar is the last settings Tab stop in both modes and stays fixed', async ({ page }) => {
  test.setTimeout(180_000);
  await page.setViewportSize({ width: 1280, height: 800 });
  await openApp(page);
  const DISPLAYS = [
    ['stacked', async () => {}],
    ['rail with a section', () => page.getByRole('button', { name: 'Collapse settings to icons', exact: true }).click()],
    ['rail alone', () => page.getByRole('button', { name: 'Close section', exact: true }).click()]
  ];
  for (const mode of ['circular', 'linear']) for (const [display, show] of DISPLAYS) {
    await showDrawing(page, { kind: mode });
    await show();
    const order = await page.evaluate(() => {
      const visible = (element) => element.checkVisibility({ visibilityProperty: true, opacityProperty: false });
      const stops = Array.from(document.querySelector('.settings-pane').querySelectorAll(
        'a[href], button, input, select, textarea, summary, [tabindex]'
      )).filter((element) => visible(element) && !element.disabled && element.tabIndex >= 0);
      const bar = document.querySelector('.generate-bar');
      const box = bar.getBoundingClientRect();
      return {
        last: stops.at(-1)?.getAttribute('aria-label') || '',
        shown: visible(stops.at(-1)) && box.width > 0 && box.height > 0,
        position: getComputedStyle(bar).position,
        bottomGap: Math.round(innerHeight - box.bottom)
      };
    });
    expect(order, `${mode}, ${display}`).toEqual({ last: 'Generate Diagram', shown: true, position: 'fixed', bottomGap: 32 });
    if (display === 'rail alone') await page.getByRole('button', { name: 'Expand settings', exact: true }).click();
  }
});

// The buttons the icon rail adds (its entries with short names, the two
// switches, the close button, the compact Generate) pass the same name audits.
test('the icon rail buttons have stable author-provided names', async ({ page }) => {
  test.setTimeout(180_000);
  await page.setViewportSize({ width: 1280, height: 800 });
  await openApp(page);
  await showDrawing(page, { kind: 'linear' });
  const problems = [];
  const record = async (label) => {
    const audit = await auditButtons(page);
    problems.push(...audit.problems.map((problem) => `${label}: ${problem}`));
    problems.push(...(await auditStateNames(page)).map((change) => `${label}: name changes with state: ${change}`));
  };
  await record('stacked');
  await page.getByRole('button', { name: 'Collapse settings to icons', exact: true }).click();
  await record('rail with a section');
  await page.getByRole('button', { name: 'Close section', exact: true }).click();
  await record('rail alone');
  expect(problems).toEqual([]);
  // A rail entry shows a short name and is named for what it does.
  const entries = page.getByRole('navigation', { name: 'Settings sections' }).getByRole('button');
  expect(await entries.evaluateAll((buttons) => buttons.every((button) => /^Go to \S/.test(button.getAttribute('aria-label'))
    && button.textContent.trim() && !button.hasAttribute('title')))).toBe(true);
});

// UI-09: a control disabled for a reason the section does not show names it
// in one visible line that the control references.
test('disabled Single-record and LOSAT cache controls reference a visible reason', async ({ page }) => {
  test.setTimeout(180_000);
  await openApp(page);
  await circularFileInput(page, 'gb')
    .setInputFiles({ name: 'HmmtDNA.gbk', mimeType: 'text/plain', buffer: Buffer.from(genbank) });
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length),
    { timeout: 120_000 }).toBeGreaterThan(0);
  await page.evaluate(() => document.querySelectorAll('details').forEach((details) => { details.open = true; }));
  for (const name of ['Circular record label', 'Circular record subtitle', 'Circular region start', 'Circular region end',
    'Circular reverse complement', 'Save Raw LOSAT TSV', 'Clear LOSAT results']) {
    // The LOSAT cache buttons name their reason in the one line "No LOSAT results yet".
    const expected = /LOSAT/.test(name) ? /^No LOSAT results yet$/ : /^Available /;
    const control = page.getByLabel(name, { exact: true }).or(page.getByRole('button', { name, exact: true })).first();
    await expect(control, name).toBeDisabled();
    const reason = await control.evaluate((element) => (element.getAttribute('aria-describedby') || '').split(/\s+/)
      .map((id) => document.getElementById(id)).filter((target) => target?.checkVisibility()
        && /^(Available |No LOSAT results yet$)/.test(target.textContent.trim())).map((target) => target.textContent.trim())[0] || '');
    expect(reason, `${name} names why it is disabled`).toMatch(expected);
  }
});

// The visible choice dialogs and the element that has focus.
const focusState = (page) => page.evaluate(() => {
  const active = document.activeElement;
  return {
    inDialog: Boolean(active?.closest('[role="dialog"][aria-modal="true"]')),
    inPopup: Boolean(active?.closest('.feature-popup')),
    name: active?.getAttribute('aria-label') || active?.textContent?.replace(/\s+/g, ' ').trim().slice(0, 40) || active?.tagName
  };
});

const CHOICE_DIALOGS = [
  ['featureVisibilityScopeDialog', { scopes: [{ id: 'product', label: 'All with this product', description: 'Product' }] }, 'Feature Visibility Scope'],
  ['labelTextScopeDialog', { sourceText: 'ND1', matchingCount: 2, featureId: 'f1' }, 'Label Text Scope'],
  ['hiddenLabelTextDialog', { featureId: '', reason: '' }, 'Label Not Shown'],
  ['labelOnDialog', { reason: 'hidden', featureType: 'CDS' }, 'Feature Is Hidden'],
  ['featureStyleScopeDialog', { kind: 'fill' }, 'Color Change Scope'],
  ['legendRenameDialog', { mode: 'scope', oldCaption: 'CDS', newCaption: 'Coding', siblingCount: 1 }, 'Legend Name Scope'],
  ['resetColorDialog', { siblingCount: 1, caption: 'CDS' }, 'Reset Fill Color'],
  // The app's prompt that replaced the native confirm() boxes.
  ['choicePrompt', {
    title: 'Add this color rule?', description: 'The pattern may be slow.',
    actions: [{ id: 'add', label: 'Add rule', tone: 'primary' }], cancelLabel: 'Edit pattern'
  }, 'Add this color rule?']
];

// UI-02, UI-03, UI-04: each choice dialog is a named modal that takes focus,
// keeps Tab inside, cancels on Escape without closing the feature popup, and
// returns focus to its opener; the popup takes focus from the keyboard opener
// and returns it on Escape and Close; the drawer tabs announce the shown tab.
test('choice dialogs and the feature popup move focus in and back, and drawer tabs announce the shown tab', async ({ browser }) => {
  test.setTimeout(300_000);
  const page = await load(browser, seeds.circular);
  try {
    await popup(page);
    const featurePopup = page.locator('.feature-popup');
    const opener = featurePopup.getByRole('button', { name: 'Close feature popup', exact: true });
    for (const [dialogState, fields, heading] of CHOICE_DIALOGS) {
      await opener.focus();
      await page.evaluate(({ dialogState, fields }) => {
        Object.assign(window.__GBDRAW_APP__[dialogState], fields, { show: true });
      }, { dialogState, fields });
      const dialog = page.getByRole('dialog', { name: heading });
      await expect(dialog, heading).toHaveAttribute('aria-modal', 'true');
      await expect.poll(() => focusState(page), heading).toMatchObject({ inDialog: true });
      const stops = await dialog.locator('button:enabled').count();
      for (const key of [...Array(stops + 1).fill('Tab'), ...Array(stops + 1).fill('Shift+Tab')]) {
        await page.keyboard.press(key);
        expect((await focusState(page)).inDialog, `${heading}: ${key} stays inside`).toBe(true);
      }
      await page.keyboard.press('Escape');
      // Cancel settles outside History (OV-161), so the dialog closes at once.
      await expect(dialog, `${heading} closes on Escape`).toHaveCount(0);
      await expect(featurePopup, `${heading}: Escape keeps the popup`).toBeVisible();
      await expect(opener, `${heading}: focus returns`).toBeFocused();
    }

    await opener.click();
    await expect(featurePopup).toHaveCount(0);
    const search = page.getByRole('searchbox', { name: 'Search features' });
    await search.fill('ND1');
    await search.press('Enter');
    const open = page.getByRole('button', { name: 'Open active feature', exact: true });
    for (const close of ['Escape', 'Close feature popup']) {
      await open.focus();
      await page.keyboard.press('Enter');
      await expect(featurePopup).toBeVisible();
      await expect.poll(() => focusState(page), 'focus moves into the popup').toMatchObject({ inPopup: true });
      if (close === 'Escape') await page.keyboard.press('Escape');
      else { await opener.focus(); await page.keyboard.press('Enter'); }
      await expect(featurePopup).toHaveCount(0);
      await expect(open, `${close} returns focus to the opener`).toBeFocused();
    }

    if (!await page.locator('.right-drawer').isVisible()) await page.locator('.drawer-toggle').click();
    const drawer = page.locator('.right-drawer');
    for (const tab of ['Legend', 'Features']) {
      await drawer.getByRole('button', { name: tab, exact: true }).click();
      const tabs = await drawer.locator('button[aria-controls^="right-drawer-panel-"]').evaluateAll((buttons) => buttons
        .map((button) => ({ name: button.textContent.trim(), pressed: button.getAttribute('aria-pressed'),
          panel: Boolean(document.getElementById(button.getAttribute('aria-controls'))?.checkVisibility()) })));
      expect(tabs, tab).toEqual(['Legend', 'Features', 'Similarity groups'].map((name) => ({
        name, pressed: String(name === tab), panel: name === tab })));
    }
    for (const placeholder of ['Search similarity groups...']) {
      await expect(drawer.locator(`input[placeholder="${placeholder}"]`)).toHaveAttribute('aria-label', 'Search similarity groups');
    }
    await expect(drawer.locator('select:has(option[value="member_count"])')).toHaveAttribute('aria-label', 'Sort similarity groups');
  } finally { await page.context().close(); }
});

// #941 residual: Escape closes only the top layer. A feature popup opened from
// the Editor drawer closes on Escape and Close with the drawer still open, and
// focus returns to the drawer's Edit button; a second Escape closes the drawer.
test('a feature popup opened from the Editor drawer returns focus to its Edit button', async ({ browser }) => {
  test.setTimeout(300_000);
  const page = await load(browser, seeds.circular);
  try {
    if (!await page.locator('.right-drawer').isVisible()) await page.locator('.drawer-toggle').click();
    const drawer = page.locator('.right-drawer');
    const featurePopup = page.locator('.feature-popup');
    const edit = drawer.getByRole('button', { name: 'Edit', exact: true }).first();
    for (const close of ['Escape', 'Close feature popup']) {
      await edit.focus();
      await page.keyboard.press('Enter');
      await expect(featurePopup).toBeVisible();
      await expect.poll(() => focusState(page), 'focus moves into the popup').toMatchObject({ inPopup: true });
      if (close === 'Escape') await page.keyboard.press('Escape');
      else await featurePopup.getByRole('button', { name: close, exact: true }).press('Enter');
      await expect(featurePopup).toHaveCount(0);
      await expect(drawer, `${close} keeps the drawer open`).toBeVisible();
      await expect(edit, `${close} returns focus to the drawer's Edit button`).toBeFocused();
    }
    await page.keyboard.press('Escape');
    await expect(page.locator('.drawer-toggle')).toHaveAttribute('aria-expanded', 'false');
  } finally { await page.context().close(); }
});

// UI-02 (Owner Q1, Q2 pattern): Label Not Shown asks before anything is
// written, so Cancel applies nothing and records no History step; the popup
// stays open and focus returns to the label text.
test('Label Not Shown Cancel applies nothing and returns focus to the label text', async ({ browser }) => {
  test.setTimeout(300_000);
  const { evaluateWithRetainedPromise } = require('./helpers/app-lifecycle.cjs');
  const { generate } = require('./helpers/mode-transition.cjs');
  const page = await load(browser, seeds.circular);
  try {
    // Show Labels None draws no label, so a text edit leaves its feature unlabeled.
    await page.evaluate(() => { window.__GBDRAW_APP__.form.labels_mode = 'none'; });
    await generate(page);
    const before = await evaluateWithRetainedPromise(page, async () => {
      const app = window.__GBDRAW_APP__;
      const feature = app.extractedFeatures.find((item) => item.type === 'CDS' && !app.getEditableLabelByFeatureId(item.svg_id));
      if (!feature) return null;
      await app.openFeatureEditorFromList(feature, null);
      return { overrides: JSON.stringify(app.featureOverrides), undo: window.__GBDRAW_HISTORY__.getUndoCount() };
    });
    expect(before, 'a feature without a drawn label').not.toBeNull();
    // The legend Label names both of its controls (aria-labelledby): 'Label', then their own label.
    const popup = page.locator('.feature-popup');
    await expect(popup.getByRole('combobox', { name: 'Label Visibility', exact: true })).toHaveCount(1);
    const text = popup.getByRole('textbox', { name: 'Label Text', exact: true });
    await text.fill('UNSHOWN_LABEL');
    await text.press('Enter');
    const dialog = page.getByRole('dialog', { name: 'Label Not Shown' });
    await expect(dialog.getByRole('button')).toHaveText([/Show this label/, /Keep hidden/, /Cancel/]);
    await expect.poll(() => focusState(page)).toMatchObject({ inDialog: true });
    await dialog.getByRole('button', { name: 'Cancel', exact: true }).click();
    await expect(dialog).toHaveCount(0);
    await expect(page.locator('.feature-popup')).toBeVisible();
    await expect(text).toBeFocused();
    await expect.poll(() => page.evaluate(() => ({ overrides: JSON.stringify(window.__GBDRAW_APP__.featureOverrides),
      undo: window.__GBDRAW_HISTORY__.getUndoCount() }))).toEqual(before);
  } finally { await page.context().close(); }
});
