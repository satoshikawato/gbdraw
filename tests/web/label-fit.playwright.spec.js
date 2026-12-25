// Labels that do not fit (LP-D43, LP-D45, LP-D48, OD-F14): overlapping labels
// open the dialog after a Generate that drew nothing; crossing leaders show a
// notice bar over the drawn figure, and its "Choose a fix" computes the rows
// Generate did not search. Apply is one History step and Generates; Cancel
// ("Keep as drawn" over a drawn figure) writes nothing. Linear region labels over other labels (LP-D68) and
// Circular region labels cut to fit their circle (LP-D87) show the notice with
// no fix (LP-D82).
const { readFileSync } = require('node:fs');
const { join } = require('node:path');
const { test, expect } = require('@playwright/test');
const { evaluateWithRetainedPromise, generateAndWaitForResult, openApp, settleLive } = require('./helpers/app-lifecycle.cjs');
const { expectLiveEqualsGenerate } = require('./helpers/live-generate-parity.cjs');
const { showDrawing } = require('./helpers/drawing-bar.cjs');
const { circularFileInput } = require('./helpers/circular-inputs.cjs');

const ROW_KINDS = ['outward_both', 'outward_vertical', 'outward_horizontal', 'smaller_font', 'tighter_rows', 'combination'];
const SCREENSHOTS = process.env.GBDRAW_LABEL_FIT_SCREENSHOTS || '';

const SARS = () => readFileSync(join(process.cwd(), 'tests/test_inputs/SARS-CoV-2.gbk'), 'utf8');
const LAMBDA = () => readFileSync(join(process.cwd(), 'tests/test_inputs/NC_001416.gb'), 'utf8');
const T5 = () => readFileSync(join(process.cwd(), 'tests/test_inputs/NC_005859.1.gb'), 'utf8');

const openWithOuterLabels = async (page, { name, text, fontSize = null, rendering = 'auto', definitionFontSize = null }) => {
  await page.setViewportSize({ width: 1440, height: 1000 });
  await openApp(page);
  await circularFileInput(page, 'gb')
    .setInputFiles({ name, mimeType: 'text/plain', buffer: Buffer.from(text) });
  await page.waitForFunction(() => window.__GBDRAW_APP__.circularRecordList.length === 1);
  await page.evaluate(({ size, labelRendering, definitionSize }) => {
    const app = window.__GBDRAW_APP__;
    app.form.labels_mode = 'out';
    if (size !== null) app.adv.label_font_size = size;
    if (definitionSize !== null) app.adv.def_font_size = definitionSize;
    app.adv.label_rendering = labelRendering;
  }, { size: fontSize, labelRendering: rendering, definitionSize: definitionFontSize });
};
const undoCount = (page) => page.evaluate(() => window.__GBDRAW_HISTORY__.getUndoCount());
const labelSettings = (page) => page.evaluate(() => {
  const { adv } = window.__GBDRAW_APP__;
  return { x: adv.outer_label_x_offset, y: adv.outer_label_y_offset, font: adv.label_font_size,
    spacing: adv.circular_label_spacing, resolveOverlaps: adv.resolve_overlaps };
});
const rowStatuses = (dialog) => dialog.locator('[data-label-fit-row]').evaluateAll((rows) => (
  rows.map((row) => [row.getAttribute('data-label-fit-row'), row.getAttribute('data-label-fit-status')])
));
const shot = async (locator, name) => {
  if (SCREENSHOTS) await locator.screenshot({ path: join(SCREENSHOTS, name) });
};
// The page at desktop and phone width, for the PR's Before | After images.
const pageShots = async (page, name) => {
  if (!SCREENSHOTS) return;
  for (const width of [1440, 390]) {
    await page.setViewportSize({ width, height: 1000 });
    await page.getByText('Result Preview', { exact: true }).scrollIntoViewIfNeeded();
    await page.screenshot({ path: join(SCREENSHOTS, `${name}-${width}.png`) });
  }
  await page.setViewportSize({ width: 1440, height: 1000 });
};

// LP-D52 (E-ROW): SARS-CoV-2 with labels Out overprints two embedded labels.
// With the Web's default Separate Strands, "separate overlapping features"
// removes the overlap, and the packer lays the outer labels out without
// crossing leaders (PD-OI-097, PACK-IF-UNFIT): the row is offered with no note.
// Its own value (Resolve Overlaps) puts one definition line over a track, so
// the figure draws with that notice only (OV-2040, open: the row does not say
// so yet). With today's placement its leaders still cross (LP-D57, OV-724);
// tests/test_web_label_fit.py pins that row, and tests/web/label-fit.test.mjs
// its note. The packer is tried beside the overlapping embedded labels too
// (OV-4449), so the outer labels fit and the dialog names only the embedded
// labels, with the rows that apply to them. The definition font is set to
// 18 px, which keeps that notice; an Auto font draws the definition at the
// largest size that clears the tracks, without a notice (PD-OI-078
// AUTO-DEFINITION-FONT-SHRINK, OV-3323).
test('overlapping labels: the dialog shows every row; Cancel writes nothing; Apply is one step that draws; Undo restores', async ({ page }) => {
  test.setTimeout(600000);
  await openWithOuterLabels(page, { name: 'SARS-CoV-2.gbk', text: SARS(), definitionFontSize: 18 });
  await generateAndWaitForResult(page, { expectedStatus: 'error', requireCommittedResult: false });
  const dialog = page.locator('[data-label-fit-dialog]');
  await expect(dialog).toBeVisible();
  await expect(dialog.getByRole('heading')).toHaveText('Labels do not fit');
  await expect(dialog.locator('[data-label-fit-records]')).toContainText('3 embedded labels at 14 px (1 label pair overlaps');
  // Python searches the rows for at most SWITCH_SEARCH_SECONDS before the
  // dialog opens; on a loaded machine the dialog computes the rows it did not
  // reach (OD-F14), so the rows are read once none is still being computed.
  await expect(dialog.locator('[data-label-fit-status="not_computed"], [data-label-fit-status="computing"]'))
    .toHaveCount(0, { timeout: 120_000 });
  const statuses = await rowStatuses(dialog);
  expect(statuses.map(([kind]) => kind)).toEqual(['smaller_font', 'radial', 'separate_features']);
  expect(statuses.filter(([, status]) => status !== 'not_found')).toEqual([['separate_features', 'found']]);
  for (const [kind, status] of statuses) {
    await expect(dialog.locator(`[data-label-fit-row="${kind}"] input[type="radio"]`))
      .toBeEnabled({ enabled: status !== 'not_found' });
  }
  const separate = dialog.locator('[data-label-fit-row="separate_features"]');
  await expect(separate).toContainText('separate overlapping features');
  await expect(separate).toContainText('Resolve Overlaps On');
  await expect(separate).toContainText(/\d[\d,]* × \d[\d,]* px/);
  await expect(separate.locator('[data-label-fit-note]')).toHaveCount(0);
  await shot(dialog.getByRole('dialog'), 'label-fit-dialog-separate-row.png');

  const before = { undo: await undoCount(page), settings: await labelSettings(page) };
  expect(before.settings.resolveOverlaps).toBe(false);
  await dialog.getByRole('button', { name: 'Cancel', exact: true }).click();
  await expect(dialog).toBeHidden();
  expect(await undoCount(page)).toBe(before.undo);
  expect(await labelSettings(page)).toEqual(before.settings);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.results.length)).toBe(0);

  await generateAndWaitForResult(page, { expectedStatus: 'error', requireCommittedResult: false });
  await expect(dialog).toBeVisible();
  // The only row with a fix is preselected.
  await expect(separate.locator('input[type="radio"]')).toBeChecked();
  const key = await page.evaluate(async () => (await import('./js/state.js')).state.resultGenerationKey.value);
  await dialog.getByRole('button', { name: 'Apply and Generate', exact: true }).click();
  // A row still being computed is finished first ("Finishing the choice being computed…").
  await expect(dialog).toBeHidden({ timeout: 120_000 });
  await expect.poll(() => page.evaluate(async () => {
    const { state } = await import('./js/state.js');
    return { key: state.resultGenerationKey.value, processing: state.processing.value, error: state.errorLog.value };
  }), { timeout: 300000 }).toEqual({ key: key + 1, processing: false, error: null });
  expect(await page.evaluate(() => window.__GBDRAW_APP__.results.length)).toBe(1);
  // No overlap and no crossing leader. The notice bar names only the definition text over a track
  // (DEF-TRACK-WARN), which this row's own value adds (Resolve Overlaps; OV-2040, open: the row does not say so).
  const notice = page.getByTestId('label-fit-notice');
  await expect(notice).toContainText('The definition text overlaps a track (1 line).');
  expect(await page.evaluate(async () => {
    const { state } = await import('./js/state.js');
    return state.labelFitReports.value[0].report.notice;
  })).toEqual([{ field: 'definition_track_overlaps', count: 1 }]);
  // The row's settings are one step (PD-OI-088); the Generate that follows is its own.
  expect(await undoCount(page)).toBe(before.undo + 2);
  expect(await page.evaluate(() => window.__GBDRAW_HISTORY__.timeline().undo[0]?.label)).toBe('Generate diagram');
  expect(await labelSettings(page)).toEqual({ ...before.settings, resolveOverlaps: true });
  await expect(page.getByLabel('Resolve Overlaps', { exact: true })).toBeChecked();

  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.undo());
  expect(await page.evaluate(() => window.__GBDRAW_HISTORY__.timeline().undo[0]?.label)).toBe('Fit labels');
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.undo());
  expect(await labelSettings(page)).toEqual(before.settings);
});

test('crossing leaders: the notice bar opens the dialog, which computes the rows; Keep as drawn keeps the figure', async ({ page }) => {
  test.setTimeout(600000);
  // Phage T5 with labels Out at the Auto size: no labels overlap and 1,713 leader pairs cross, and no order-keeping
  // placement on its ellipse is free of crossings (OV-472), so the packer keeps today's labels. Lambda at 17 px, the
  // recipe of the Python twin (tests/test_web_label_fit.py, today's placement only), fits since the packer
  // (PD-OI-097, PACK-IF-UNFIT). SARS-CoV-2 with external labels only at 14 px crossed only because labels next to
  // the origin could wrap past their neighbours (OV-1366); it fits too.
  await openWithOuterLabels(page, { name: 'NC_005859.1.gb', text: T5() });
  await generateAndWaitForResult(page);
  const notice = page.getByTestId('label-fit-notice');
  await expect(notice).toBeVisible();
  await expect(notice).toContainText(/Leader lines cross \([\d,]+ pairs\)\./);
  // OD-F14: Generate searched no row.
  expect(await page.evaluate(async () => {
    const { state } = await import('./js/state.js');
    return state.labelFitReports.value[0].report.rows.map((row) => row.status);
  })).toEqual(ROW_KINDS.map(() => 'not_computed'));
  await shot(notice, 'label-fit-notice.png');

  const before = { undo: await undoCount(page), settings: await labelSettings(page),
    result: await page.evaluate(() => window.__GBDRAW_APP__.currentResults()[0].content) };
  await notice.getByRole('button', { name: 'Choose a fix', exact: true }).click();
  const dialog = page.locator('[data-label-fit-dialog]');
  await expect(dialog).toBeVisible();
  await expect(dialog.getByRole('heading')).toHaveText('Labels do not fit');
  await expect(dialog).toContainText('The figure is drawn.');
  // The rows are computed one after another and show as they arrive. A row whose search reached the Web's bound
  // (LP-D60; T5's outward, both directions takes about 18 s natively) says so and stays not computed; no other
  // reason (a row a newer render released, say) counts as settled.
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.labelFitDialog.rows.every((row) => (
    row.status === 'found' || row.status === 'not_found'
      || (row.status === 'not_computed' && /^No value found within [\d,]+ seconds?\.$/.test(row.reason?.() ?? ''))
  ))), { timeout: 420000 }).toBe(true);
  expect((await rowStatuses(dialog)).map(([kind]) => kind)).toEqual(ROW_KINDS);
  await shot(dialog.getByRole('dialog'), 'label-fit-dialog-crossing.png');
  // A click on the row already selected is the user's choice too, though the radio fires no change event then.
  const selected = dialog.locator('input[name="label-fit-row"]:checked');
  const selectedKind = await selected.getAttribute('value');
  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const choose = app.chooseLabelFitRow;
    window.__labelFitChoices = [];
    app.chooseLabelFitRow = (kind) => { window.__labelFitChoices.push(kind); choose(kind); };
  });
  await selected.click();
  expect(await page.evaluate(() => window.__labelFitChoices)).toEqual([selectedKind]);

  // K-a (PD-OI-097): over a drawn figure the dialog's Cancel reads "Keep as drawn".
  await expect(dialog.getByRole('button', { name: 'Cancel', exact: true })).toHaveCount(0);
  await dialog.getByRole('button', { name: 'Keep as drawn', exact: true }).click();
  await expect(dialog).toBeHidden();
  await expect(notice).toBeVisible();
  expect(await undoCount(page)).toBe(before.undo);
  expect(await labelSettings(page)).toEqual(before.settings);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.currentResults()[0].content)).toBe(before.result);
});

// D-12, D-18 (OV-1606), DF-D16, DF-D25, DF-D36: MERS-CoV's organism name is drawn on one line (never wrapped)
// over the tracks at a set Default font size of 18 px (an Auto font draws the size that clears the tracks, without
// a notice: PD-OI-078 AUTO-DEFINITION-FONT-SHRINK, OV-3323), with the notice. Its band (the bold line's ink,
// OV-1854) is cleared neither by the narrowing floor nor by any Center Reserved Radius (rule L), so the dialog
// offers the font at which the one line clears the tracks and a narrow row that finds nothing (a found narrow row is
// pinned in tests/test_web_label_fit.py), and Edit Species / Strain… (E-b) closes it and shows the record's name
// field without a History step. Apply writes Record Labels > Default font size and Generates a
// figure without the notice.
test('the definition text over a track: the notice offers a smaller font and the name field', async ({ page }) => {
  test.setTimeout(600000);
  await page.setViewportSize({ width: 1440, height: 1000 });
  await openApp(page);
  await circularFileInput(page, 'gb').setInputFiles({
    name: 'MERS-CoV.gbk', mimeType: 'text/plain',
    buffer: readFileSync(join(process.cwd(), 'tests/test_inputs/MERS-CoV.gbk'))
  });
  await page.waitForFunction(() => window.__GBDRAW_APP__.circularRecordList.length === 1);
  await page.evaluate(() => { window.__GBDRAW_APP__.adv.def_font_size = 18; });
  await generateAndWaitForResult(page);
  const notice = page.getByTestId('label-fit-notice');
  await expect(notice).toBeVisible();
  await expect(notice).toContainText('The definition text overlaps a track (1 line).');
  await shot(notice, 'definition-notice.png');
  await pageShots(page, 'definition-notice-page');

  const openDialog = async () => {
    await notice.getByRole('button', { name: 'Choose a fix', exact: true }).click();
    const opened = page.locator('[data-label-fit-dialog]');
    await expect(opened).toBeVisible();
    return opened;
  };
  let dialog = await openDialog();
  await expect(dialog.locator('[data-label-fit-records]')).toContainText('1 definition line at 18 px (1 line overlaps a track)');
  const row = dialog.locator('[data-label-fit-row="smaller_definition_font"]');
  await expect(row).toHaveAttribute('data-label-fit-status', 'found', { timeout: 300000 });
  await expect(dialog.locator('[data-label-fit-row="narrow_tracks"]')).toHaveAttribute(
    'data-label-fit-status', 'not_found', { timeout: 300000 }
  );
  expect(await rowStatuses(dialog)).toEqual([['smaller_definition_font', 'found'], ['narrow_tracks', 'not_found']]);
  await expect(row).toContainText('Default font size 17.5 px');
  await shot(dialog.getByRole('dialog'), 'definition-dialog.png');

  // E-b: the name field of that record, found by its drawn record index; nothing is applied.
  const undo = await undoCount(page);
  const edit = dialog.locator('[data-label-fit-edit-record="0"]');
  await expect(edit).toHaveText('Edit Species / Strain…');
  await edit.click();
  await expect(dialog).toBeHidden();
  await expect(notice).toBeVisible();
  await expect.poll(() => page.evaluate(() => {
    const active = document.activeElement;
    return Boolean(active && (active.id === 'circular-species' || active.closest('[data-circular-record-presentation]')));
  })).toBe(true);
  expect(await undoCount(page)).toBe(undo);

  dialog = await openDialog();
  // The only row that clears the text is preselected.
  await expect(row.locator('input[type="radio"]')).toBeChecked();
  const key = await page.evaluate(async () => (await import('./js/state.js')).state.resultGenerationKey.value);
  await dialog.getByRole('button', { name: 'Apply and Generate', exact: true }).click();
  await expect(dialog).toBeHidden();
  await expect.poll(() => page.evaluate(async () => {
    const { state } = await import('./js/state.js');
    return { key: state.resultGenerationKey.value, processing: state.processing.value, error: state.errorLog.value };
  }), { timeout: 300000 }).toEqual({ key: key + 1, processing: false, error: null });
  await expect(notice).toHaveCount(0);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.adv.def_font_size)).toBe(17.5);
  // The row's setting is one step; the Generate that follows is its own.
  expect(await undoCount(page)).toBe(undo + 2);
  await pageShots(page, 'definition-fixed-page');
});

// A 6 kb linear record with the given CDS features ([location, product]).
const genbank = (name, features) => {
  const sequence = 'acgt'.repeat(1500);
  const origin = [];
  for (let start = 0; start < sequence.length; start += 60) {
    const groups = sequence.slice(start, start + 60).match(/.{1,10}/g).join(' ');
    origin.push(`${String(start + 1).padStart(9)} ${groups}`);
  }
  const feature = ([location, product]) => [`     CDS             ${location}`,
    `                     /product="${product}"`, `                     /gene="${product}"`];
  return [`LOCUS       ${name.padEnd(16)}        6000 bp    DNA     linear   UNK 01-JAN-1980`,
    `DEFINITION  ${name}.`, `ACCESSION   ${name}`, `VERSION     ${name}`, 'FEATURES             Location/Qualifiers',
    ...features.flatMap(feature), 'ORIGIN', ...origin, '//', ''].join('\n');
};
// CAPACITY-STOP (PD-OI-097): 600 long outer labels on a 6 kb map need about
// three times the room around it, even at 6 px with the outer offsets at 2.
// Python stops before placing them: nothing is drawn within seconds, and the
// dialog lists the ways to make room, with Close only.
test('labels far over the room around the map: Generate stops at once with the ways to make room and Close only', async ({ page }) => {
  test.setTimeout(600000);
  const features = Array.from({ length: 600 }, (_, index) => [`${index * 10 + 1}..${index * 10 + 9}`,
    `hypothetical protein with a long descriptive name ${index + 1}`]);
  await openWithOuterLabels(page, { name: 'capacity.gb', text: genbank('capacity', features) });
  // The time from "Rendering diagram..." to the end of the run, without the first-use runtime start.
  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const times = window.__CAPACITY_TIMES__ = {};
    window.Vue.watch(() => app.processingStatus, (value) => {
      if (value === 'Rendering diagram...' && times.rendering === undefined) times.rendering = performance.now();
    });
    window.Vue.watch(() => app.processing, (value) => {
      if (!value && times.rendering !== undefined) times.ended = performance.now();
    });
  });
  await generateAndWaitForResult(page, { expectedStatus: 'error', requireCommittedResult: false });
  const dialog = page.locator('[data-label-fit-dialog]');
  await expect(dialog).toBeVisible();
  await expect(dialog.getByRole('heading')).toHaveText('Labels do not fit');
  await expect(dialog.locator('#label-fit-description')).toHaveText(
    'Nothing was drawn. These labels need much more room than the map has, so placing them was not tried.');
  await expect(dialog.locator('[data-label-fit-records]')).toHaveText(
    /^capacity: 600 outer labels at 14 px need about \d\.\d times the room around the map\s*$/);
  await expect(dialog.locator('[data-label-fit-remedies] li')).toHaveText([
    'Label fewer features: Blacklist or Whitelist under LABEL FILTERING.',
    'Shorten the label text: a priority rule, for example gene before product.',
    'Use a smaller Label Font Size.',
    'Draw a Linear map.'
  ]);
  await expect(dialog.locator('[data-label-fit-rows]')).toHaveCount(0);
  await expect(dialog.getByRole('button')).toHaveText(['Close']);
  await expect(page.getByRole('alert').getByText(/^Labels do not fit\. Label fewer features, use a smaller Label Font Size, or draw a Linear map\. Outer labels need about \d\.\d times the room around the map\.$/)).toBeVisible();
  const undo = await undoCount(page);
  await dialog.getByRole('button', { name: 'Close', exact: true }).click();
  await expect(dialog).toBeHidden();
  expect(await undoCount(page)).toBe(undo);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.results.length)).toBe(0);
  // Before the check, placing 600 labels took minutes; the stop comes within seconds of the render's start.
  const times = await page.evaluate(() => window.__CAPACITY_TIMES__);
  expect(times.ended - times.rendering).toBeLessThan(60000);
  // OV-2179: in another UI language the record line and the alert read in that language, worded from Python's values.
  await page.locator('header select[data-ui-language]').selectOption('ja');
  await expect.poll(() => page.evaluate(() => document.documentElement.lang)).toBe('ja');
  await generateAndWaitForResult(page, { expectedStatus: 'error', requireCommittedResult: false });
  await expect(dialog).toBeVisible();
  await expect(dialog.locator('[data-label-fit-records]')).toHaveText(
    /^capacity：14 pxの外側のラベル600個には、図のまわりにあるスペースの約\d\.\d倍が必要です。\s*$/);
  await expect(dialog.locator('[data-label-fit-records] .font-semibold')).toHaveText('capacity');
  await expect(page.getByRole('alert')).toContainText(/外側のラベルには、図のまわりにあるスペースの約\d\.\d倍が必要です。/);
  await expect(page.getByRole('alert')).not.toContainText('room around the map');
  await shot(dialog, 'capacity-dialog-ja.png');
});

// The labels are pinned at 10 px, the size the OV-1155 cases were drawn at (a region label without
// its own font takes the feature label size since #1202). A row's fifth value, when given, is its label offset.
const regionsTsv = (rows) => ['set_id\tid\tmark\tstart\tend\tlabel\tlabel_font_size\tlabel_offset',
  ...rows.map(([id, start, end, label, offset = '']) => `regions\t${id}\thighlight\t${start}\t${end}\t${label}\t10\t${offset}`),
  ''].join('\n');
const annotationsPanel = (page) => page.locator('details').filter({ has: page.locator('summary[aria-label="Region Annotations"]') });
const generateLinear = async (page, name, features, regions, { separateStrands = true } = {}) => {
  test.setTimeout(600000);
  await page.setViewportSize({ width: 1440, height: 1000 });
  await openApp(page);
  await showDrawing(page, { kind: 'linear' });
  await page.waitForFunction(() => window.__GBDRAW_APP__?.mode === 'linear');
  await page.evaluate(async ({ text, file, separate }) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearSeqPrimaryFile(0, 'gb', new File([text], file, { type: 'text/plain', lastModified: 1000 }));
    app.form.show_labels_linear = 'all';
    app.form.linear_track_layout = 'above';
    app.form.separate_strands = separate;
    await window.Vue.nextTick();
  }, { text: genbank(name, features), file: `${name}.gb`, separate: separateStrands });
  await annotationsPanel(page).locator('input[type=file]')
    .setInputFiles({ name: 'regions.tsv', mimeType: 'text/tab-separated-values', buffer: Buffer.from(regionsTsv(regions)) });
  await page.waitForFunction(() => window.__GBDRAW_APP__.annotationSets.length === 1);
  await generateAndWaitForResult(page);
};

// LP-D68, LP-D77, LP-D82 (OV-1155): a region label among tRNA labels and their leaders that no move
// clears (the input of the Python test of this notice, with the Web's separate strands). The figure is
// drawn with the overlap; the notice counts it and offers no "Choose a fix", as the report has no rows.
// Two close regions with long labels no longer serve: the second label moves past the first.
test('Linear region labels over other labels: the notice counts them and offers no fix', async ({ page }) => {
  await generateLinear(page, 'adjacent', [
    ['600..615', 'tRNA-Leu with a long product name 0'], ['1475..1490', 'tRNA-Pro with a long product name 1'],
    ['1750..1765', 'tRNA-Leu with a long product name 2'], ['3000..3300', 'photosystem II protein D1']],
  [['r0', 1790, 1810, 'A long region label here0', 36], ['r1', 1430, 1450, 'Ra label1', 0]]);
  const notice = page.getByTestId('label-fit-notice');
  await expect(notice).toBeVisible();
  await expect(notice).toContainText('Region labels overlap other labels or lines (1).');
  await expect(notice.getByRole('button')).toHaveCount(0);
  expect(await page.evaluate(async () => {
    const { state } = await import('./js/state.js');
    return state.labelFitReports.value[0].report.rows.length;
  })).toBe(0);
  await pageShots(page, 'linear-region-notice');
});

// LP-D87 (OV-1210): a Circular region label longer than its circle is drawn
// curved with what fits, its start and an ellipsis; the notice counts the cut
// label and offers no "Choose a fix".
test('a Circular region label longer than its circle: the notice counts it as cut and offers no fix', async ({ page }) => {
  test.setTimeout(600000);
  await page.setViewportSize({ width: 1440, height: 1000 });
  await openApp(page);
  await circularFileInput(page, 'gb').setInputFiles({ name: 'cut.gb', mimeType: 'text/plain',
    buffer: Buffer.from(genbank('cut', [['3000..3300', 'photosystem II protein D1']])) });
  await page.waitForFunction(() => window.__GBDRAW_APP__.circularRecordList.length === 1);
  await annotationsPanel(page).locator('input[type=file]').setInputFiles({ name: 'regions.tsv',
    mimeType: 'text/tab-separated-values', buffer: Buffer.from(regionsTsv([['r0', 1000, 1100, 'a long region label '.repeat(40).trim()]])) });
  await page.waitForFunction(() => window.__GBDRAW_APP__.annotationSets.length === 1);
  await generateAndWaitForResult(page);
  const notice = page.getByTestId('label-fit-notice');
  await expect(notice).toBeVisible();
  await expect(notice).toContainText('Region labels are cut to fit their circle (1).');
  await expect(notice.getByRole('button')).toHaveCount(0);
  expect(await page.evaluate(async () => {
    const { state } = await import('./js/state.js');
    return state.labelFitReports.value[0].report.rows.length;
  })).toBe(0);
  const shown = await page.evaluate(() => {
    const svg = new DOMParser().parseFromString(window.__GBDRAW_APP__.currentResults()[0].content, 'image/svg+xml');
    return svg.querySelector('[data-gbdraw-annotation-id] textPath')?.textContent ?? '';
  });
  expect(shown.startsWith('a long region label')).toBe(true);
  expect(shown.endsWith('\u2026')).toBe(true);
  await pageShots(page, 'circular-region-cut-notice');
});

// LP-D86 (OV-1208): in the tobacco Gallery figure, the GC ring set to 0.58 x R
// leaves the region labels drawn inside their ring no room; the figure keeps
// the set radii and the notice counts the four labels on the GC ring, with no
// "Choose a fix".
test('Circular region labels left no room by set radii: the notice counts them and offers no fix', async ({ page }) => {
  test.setTimeout(600000);
  await page.setViewportSize({ width: 1440, height: 1000 });
  await openApp(page);
  await page.locator('input[type=file][accept*=".gbdraw"]')
    .setInputFiles(join(process.cwd(), 'gbdraw/web/gallery/sessions/tobacco-chloroplast.gbdraw'));
  await page.waitForFunction(() => !window.__GBDRAW_APP__.sessionImportPending, null, { timeout: 180000 });
  await page.evaluate(() => {
    window.__GBDRAW_APP__.adv.circular_track_slots.find((row) => row.id === 'gc_content').radius = '0.58';
  });
  await generateAndWaitForResult(page);
  const notice = page.getByTestId('label-fit-notice');
  await expect(notice).toBeVisible();
  await expect(notice).toContainText('Region labels lie on other tracks: the set track radii leave them no room (4).');
  await expect(notice.getByRole('button')).toHaveCount(0);
  expect(await page.evaluate(async () => {
    const { state } = await import('./js/state.js');
    return state.labelFitReports.value[0].report.rows.length;
  })).toBe(0);
  await pageShots(page, 'circular-region-no-room-notice');
});

// LP-D82 (e'): on one strand the control region's label meets only the tRNA-Leu leader, so it
// is drawn in front of the leader lines on a white backing, outside its
// annotation's group. A click on it still selects that annotation's row.
test('a region label drawn in front of the leader lines selects its annotation', async ({ page }) => {
  await generateLinear(page, 'left_end',
    [['190..210', 'tRNA-Leu'], ['complement(3000..3300)', 'photosystem II protein D1']],
    [['r0', 1, 300, 'Mitochondrial control region']], { separateStrands: false });
  await expect(page.getByTestId('label-fit-notice')).toHaveCount(0);
  const front = page.locator('.origin-top svg [data-gbdraw-region-label-for]');
  await expect(front).toHaveCount(1);
  await expect(front.locator('rect')).toHaveAttribute('fill-opacity', '0.7');
  await annotationsPanel(page).evaluate((details) => { details.open = true; });
  await front.locator('text').click();
  expect(await page.evaluate(() => window.__GBDRAW_APP__.selectedAnnotation?.id)).toBe('r0');
  await expect(annotationsPanel(page).locator('.border-blue-400')).toHaveCount(1);
});

// CIR-RGN-FRONT (OV-3156): on lambda with labels Out, only leader lines run behind "Replication" and
// "Lysis", so they are drawn in front of them on a white rounded backing, outside their annotations'
// groups, as in Linear, and the notice counts no region label. A click on one selects its annotation's row, a
// colour edit redraws it at once, and Generate then draws the same figure.
test('a Circular region label drawn in front of the leader lines selects its annotation', async ({ page }) => {
  test.setTimeout(600000);
  await openWithOuterLabels(page, { name: 'lambda.gb', text: LAMBDA() });
  const rows = [['head', 1, 9500, 'Head genes'], ['tail', 9600, 19000, 'Tail genes'], ['b2', 22000, 27000, 'b2 region'],
    ['int', 27500, 29500, 'Integration'], ['early', 33000, 38000, 'Early left'], ['repl', 38500, 40500, 'Replication'],
    ['lysis', 44000, 46500, 'Lysis']];
  const tsv = ['set_id\tid\tmark\tstart\tend\tlabel\tlabel_orientation\tlabel_font_size',
    ...rows.map(([id, start, end, label]) => `regions\t${id}\tline\t${start}\t${end}\t${label}\thorizontal\t14`), ''].join('\n');
  await annotationsPanel(page).locator('input[type=file]')
    .setInputFiles({ name: 'regions.tsv', mimeType: 'text/tab-separated-values', buffer: Buffer.from(tsv) });
  await page.waitForFunction(() => window.__GBDRAW_APP__.annotationSets.length === 1);
  await generateAndWaitForResult(page);
  await expect(page.getByTestId('label-fit-notice').filter({ hasText: 'Region labels' })).toHaveCount(0);
  const front = page.locator('.origin-top svg [data-gbdraw-region-label-for]');
  await expect(front).toHaveCount(2);
  expect(await front.evaluateAll((items) => items.map((item) => [
    item.closest('svg').querySelector(`[id="${item.getAttribute('data-gbdraw-region-label-for')}"]`)
      ?.getAttribute('data-gbdraw-annotation-id'),
    item.firstElementChild.tagName, item.firstElementChild.getAttribute('fill-opacity'),
    item.firstElementChild.getAttribute('rx'), item.querySelector('text')?.textContent
  ]))).toEqual([['repl', 'rect', '0.7', '2.52', 'Replication'], ['lysis', 'rect', '0.7', '2.52', 'Lysis']]);
  // The letters on top of the backing are what the pointer meets over the label.
  const replication = front.filter({ hasText: 'Replication' }).locator('text');
  const box = await replication.boundingBox();
  expect(await page.evaluate(({ x, y }) => document.elementFromPoint(x, y)?.closest('[data-gbdraw-region-label-for]')
    ?.textContent, { x: box.x + box.width / 2, y: box.y + box.height / 2 })).toBe('Replication');
  await annotationsPanel(page).evaluate((details) => { details.open = true; });
  await replication.hover();
  await replication.click();
  expect(await page.evaluate(() => window.__GBDRAW_APP__.selectedAnnotation?.id)).toBe('repl');
  const row = annotationsPanel(page).locator('.border-blue-400');
  await expect(row).toHaveCount(1);
  await expect(row.getByLabel('Annotation label', { exact: true })).toHaveValue('Replication');
  // A colour applies at once (PD-OI-103): the live redraw keeps both labels in front, and Generate draws the same
  // figure (R3).
  await row.getByLabel('Annotation fill color', { exact: true }).fill('#cc3311');
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.annotationSets[0].annotations
    .find((item) => item.id === 'repl')?.style?.fill)).toBe('#cc3311');
  await settleLive(page);
  await expect(front).toHaveCount(2);
  await expectLiveEqualsGenerate(page, { label: 'Circular region label in front of the leader lines' });
  await expect(front).toHaveCount(2);
});
