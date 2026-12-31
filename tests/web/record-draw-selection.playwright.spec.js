// Record selection (PD-OI-091, DESIGN 9): each record of a multi-record file
// is drawn or left out per drawing. The cases build their GenBank files here.
const { test, expect } = require('@playwright/test');
const {
  evaluateWithRetainedPromise,
  generateAndWaitForResult,
  openApp,
  openLinearFileCards,
  expectSessionLoadedWithoutWarnings,
} = require('./helpers/app-lifecycle.cjs');
const { showDrawing } = require('./helpers/drawing-bar.cjs');

test.describe.configure({ retries: 0 });

const record = (id, { repeats = 100, trna = false } = {}) => {
  const sequence = 'atg'.repeat(repeats);
  const origin = sequence.match(/.{1,60}/g).map((chunk, index) => (
    `${String(index * 60 + 1).padStart(9)} ${chunk.match(/.{1,10}/g).join(' ')}`
  )).join('\n');
  const features = [
    '     CDS             1..90',
    `                     /locus_tag="${id}_1"`,
    ...(trna ? ['     tRNA            121..180', `                     /locus_tag="${id}_t"`] : [])
  ].join('\n');
  return `LOCUS       ${id.padEnd(24)} ${sequence.length} bp    DNA     linear   UNA 01-JAN-2000
DEFINITION  record selection browser test.
ACCESSION   ${id}
VERSION     ${id}
KEYWORDS    .
SOURCE      synthetic construct
  ORGANISM  synthetic construct
            .
FEATURES             Location/Qualifiers
${features}
ORIGIN
${origin}
//
`;
};
const genbank = (records) => records.map((entry) => (typeof entry === 'string' ? record(entry) : record(entry.id, entry))).join('');

const observeRequests = (page) => page.addInitScript(() => {
  window.__GBDRAW_REQUESTS__ = [];
  const nativePostMessage = Worker.prototype.postMessage;
  Worker.prototype.postMessage = function trackedRequest(message, transfer) {
    if (message?.type === 'run' && message.payload?.request) {
      window.__GBDRAW_REQUESTS__.push(structuredClone(message.payload.request));
    }
    return transfer === undefined ? nativePostMessage.call(this, message) : nativePostMessage.call(this, message, transfer);
  };
});
const lastRequest = (page) => page.evaluate(() => structuredClone(window.__GBDRAW_REQUESTS__.at(-1) || null));
const drawnRecordIds = (page) => page.evaluate(() => window.__GBDRAW_APP__.currentResults().map((result) => {
  const svg = new DOMParser().parseFromString(String(result.content || ''), 'image/svg+xml');
  return [...new Set([...svg.querySelectorAll('g[data-gbdraw-record-id]')]
    .map((element) => element.getAttribute('data-gbdraw-record-id')))];
}));

const openLinear = async (page) => {
  await observeRequests(page);
  await openApp(page);
  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gb');
    Object.assign(app.form, { show_gc: false, show_skew: false, show_labels_linear: 'none' });
  });
};
// Uploads a File into card `index` (or a new File card) as the file input does.
const uploadLinear = (page, name, text, { newFile = false, index = 0 } = {}) => evaluateWithRetainedPromise(page, async (args) => {
  const app = window.__GBDRAW_APP__;
  const file = new File([args.text], args.name, { type: 'text/plain', lastModified: 1 });
  if (args.newFile) await app.addLinearSourceFiles([file]);
  else app.setLinearSeqPrimaryFile(args.index, 'gb', file);
  await app.refreshLinearRecordSelectors();
}, { name, text, newFile, index });
const linearState = (page) => page.evaluate(() => {
  const app = window.__GBDRAW_APP__;
  return app.linearSeqs.map((seq) => ({
    id: seq.region_record_id, drawn: app.recordSelection.isDrawn('linear', seq.uid)
  }));
});
const card = (page, recordId) => page.locator(`[data-linear-record-card="${recordId}"]`);
const cardOf = async (page, recordId) => card(page, await page.evaluate(
  (id) => window.__GBDRAW_APP__.linearSeqs.find((seq) => seq.region_record_id === id).uid, recordId
));
const openRecords = async (page, fileIndex = 0) => {
  const records = page.locator('[data-linear-source-card]').nth(fileIndex).locator('[data-linear-source-records]');
  if (await records.getAttribute('open') === null) await records.locator(':scope > summary').press('Enter');
  return records;
};
const drawCheckbox = async (page, recordId) => {
  const options = (await cardOf(page, recordId)).locator('[data-linear-record-options]');
  if (await options.getAttribute('open') === null) await options.locator(':scope > summary').click();
  return options.getByRole('checkbox', { name: 'Draw this record', exact: true });
};
const undo = (page) => evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.undo());
const saveSession = async (page, title) => {
  const download = page.waitForEvent('download');
  await evaluateWithRetainedPromise(page, async (value) => {
    window.__GBDRAW_APP__.sessionTitle = value;
    await window.__GBDRAW_APP__.saveSessionWithTitle();
  }, title);
  return (await download).path();
};
const loadSession = async (page, path) => {
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(path);
  await expectSessionLoadedWithoutWarnings(page);
  await openLinearFileCards(page);
};

test('a Linear record turned OFF leaves the request, its pairs, and its row, and returns to its row when ON', async ({ page }) => {
  test.setTimeout(300_000);
  await openLinear(page);
  await uploadLinear(page, 'three.gb', genbank(['R1', 'R2', 'R3']));
  await expect.poll(() => linearState(page)).toEqual([
    { id: 'R1', drawn: true }, { id: 'R2', drawn: true }, { id: 'R3', drawn: true }
  ]);
  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    Object.assign(app.adv, { min_bitscore: 0, evalue: 1, identity: 0, alignment_length: 0 });
    app.losatExecution.executionMode = 'serial';
    await app.setLinearRecordLayoutEnabled(true);
    app.linearSeqs.forEach((seq, index) => app.setLinearRecordRow(seq.uid, index + 1));
    await app.setLinearComparisonGlobalAction('losat');
  });
  const records = await openRecords(page);
  await expect(records.locator(':scope > summary')).toHaveText(/Number of records: 3 · 3 drawn/);

  const draw = await drawCheckbox(page, 'R2');
  await draw.uncheck();
  await expect(records.locator(':scope > summary')).toHaveText(/Number of records: 3 · 2 drawn/);
  const r2Options = (await cardOf(page, 'R2')).locator('[data-linear-record-options]');
  await r2Options.locator(':scope > summary').click();
  await expect(r2Options).not.toHaveAttribute('open', '');
  await expect(r2Options.locator('[data-record-off-badge]')).toHaveText('OFF');
  await expect(r2Options.locator(':scope > summary')).toHaveClass(/opacity-60/);

  await generateAndWaitForResult(page);
  const off = await lastRequest(page);
  expect(off.records.map((entry) => entry.presentation.gridRow)).toEqual([1, 3]);
  expect(off.comparisons.map((entry) => [entry.queryRecordIndex, entry.subjectRecordIndex])).toEqual([[0, 1]]);
  expect(await drawnRecordIds(page)).toEqual([['R1', 'R3']]);

  await (await drawCheckbox(page, 'R2')).check();
  await generateAndWaitForResult(page);
  const on = await lastRequest(page);
  expect(on.records.map((entry) => entry.presentation.gridRow)).toEqual([1, 2, 3]);
  expect(on.comparisons.map((entry) => [entry.queryRecordIndex, entry.subjectRecordIndex])).toEqual([[0, 1], [1, 2]]);
  expect(await drawnRecordIds(page)).toEqual([['R1', 'R2', 'R3']]);

  // An unplaced draft's endpoints offer the drawn cards by card number (review #992, finding 2).
  await (await drawCheckbox(page, 'R2')).uncheck();
  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const [a, , c] = app.linearSeqs.map((seq) => seq.uid);
    const edge = (id) => ({ id, queryUid: a, subjectUid: c, included: true, fileActive: false,
      losatFilenameActive: false, source: 'losat', file: null, losatFilename: '' });
    Object.assign(app.linearComparisonPlan, { mode: 'selected', edges: [edge('first'), edge('again')] });
  });
  const unplaced = page.locator('[data-linear-unplaced-draft="again"] select').first();
  await expect.poll(() => unplaced.locator('option').allTextContents()).toEqual(['From #1', 'From #3']);
});

test('OV-4225: a pair names its records by their card numbers when a card before them is OFF', async ({ page }) => {
  test.setTimeout(300_000);
  await openLinear(page);
  await uploadLinear(page, 'three.gb', genbank(['R1', 'R2', 'R3']));
  await expect.poll(() => linearState(page)).toEqual([
    { id: 'R1', drawn: true }, { id: 'R2', drawn: true }, { id: 'R3', drawn: true }
  ]);
  await openRecords(page);
  await (await drawCheckbox(page, 'R1')).uncheck();
  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    await app.setLinearRecordLayoutEnabled(true);
    app.linearSeqs.forEach((seq, index) => app.setLinearRecordRow(seq.uid, index + 1));
    const [, b, c] = app.linearSeqs.map((seq) => seq.uid);
    Object.assign(app.linearComparisonPlan, { mode: 'selected', defaultSource: 'upload', edges: [{
      id: 'bc', queryUid: b, subjectUid: c, included: true, fileActive: false,
      losatFilenameActive: false, source: 'upload', file: null, losatFilename: ''
    }] });
  });
  // The pair row: its group name and its record prefixes say #2 and #3, as the card badges do.
  const pairRow = page.locator('[data-linear-comparison-pair-row]');
  await expect(pairRow).toHaveCount(1);
  await expect(pairRow.locator(':scope > legend')).toHaveText(/^#2 → #3 /);
  await expect(pairRow.locator('[data-linear-comparison-pair-names]')).toHaveText(/^#2.*→ #3/);

  // Generate asks about the pair without a BLAST TSV and names it the same way.
  const result = await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis());
  expect(result).toEqual({ status: 'blocked', reason: 'missing-blast-tsv' });
  const dialog = page.getByRole('dialog', { name: 'BLAST TSV missing' });
  const row = dialog.locator('[data-missing-blast-tsv-row]');
  await expect(row).toHaveText([/^#2 → #3\s*#2.*→ #3/]);
  await expect(dialog.getByRole('button', { name: 'Choose file for the BLAST TSV of #2 → #3' })).toBeVisible();
});

test('OV-4225: a Generate error names its pair by the card numbers when a card before it is OFF', async ({ page }) => {
  test.setTimeout(300_000);
  await openLinear(page);
  await uploadLinear(page, 'four.gb', genbank(['R1', 'R2', 'R3', 'R4']));
  await expect.poll(() => linearState(page)).toHaveLength(4);
  await openRecords(page);
  await (await drawCheckbox(page, 'R1')).uncheck();
  // The plan issue of the pair R3 → R4 (Upload under Collinear blocks), raised before the unit search.
  const reason = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    await app.setLinearRecordLayoutEnabled(true);
    app.linearSeqs.forEach((seq, index) => app.setLinearRecordRow(seq.uid, index + 1));
    await app.setLinearComparisonGlobalAction('losat');
    app.setLinearComparisonLosatMode('blastp');
    app.setLinearComparisonLosatpMode('collinear');
    const [losatEdgeKey, uploadEdgeKey] = app.linearComparisonResolution.edges.map((edge) => edge.edgeKey);
    app.setLinearComparisonGapAction(losatEdgeKey, 'losat');
    app.setLinearComparisonGapAction(uploadEdgeKey, 'upload');
    await app.runAnalysis();
    return app.errorLog?.context?.reason;
  });
  expect(reason).toBe('SELECTED_PAIRS_NEED_PAIRWISE');
  await expect(page.getByRole('alert', { name: 'Generation Error' })).toContainText('Pair: #3 to #4. ');
});

test('an upload with 25 records opens its list; search, sort, bulk OFF, and the D-06 question', async ({ page, browser }) => {
  test.setTimeout(300_000);
  await openLinear(page);
  const ids = Array.from({ length: 25 }, (_, index) => `contig_${index + 1}`);
  await uploadLinear(page, 'draft.gb', genbank(ids.map((id, index) => ({ id, repeats: 50 + index }))));
  const dialog = page.locator('[data-record-list-dialog]');
  await expect(dialog).toBeVisible();
  await expect(dialog.locator('[data-record-list-count]')).toHaveText('25 of 25 records drawn');
  const rowIds = () => dialog.locator('[data-record-list-row]').evaluateAll((inputs) => inputs.map(
    // The record ID the row's checkbox labels (whole in its text; the house tooltip shows it while it is cut).
    (input) => input.labels[0].querySelector('[data-cut-text]').textContent.trim()
  ));

  await dialog.getByRole('combobox', { name: 'Sort', exact: true }).selectOption('id-asc');
  expect((await rowIds()).slice(0, 3)).toEqual(['contig_1', 'contig_2', 'contig_3']);
  await dialog.getByRole('combobox', { name: 'Sort', exact: true }).selectOption('length-desc');
  expect((await rowIds())[0]).toBe('contig_25');
  await dialog.getByLabel('Search record IDs', { exact: true }).fill('contig_1');
  expect((await rowIds()).sort()).toEqual(['contig_1', ...ids.slice(9, 19)].sort());
  await dialog.getByRole('button', { name: 'Select none', exact: true }).click();
  await expect(dialog.locator('[data-record-list-count]')).toHaveText('14 of 25 records drawn');
  // The drawing order is the file order whatever the list shows.
  expect((await linearState(page)).map((entry) => entry.id)).toEqual(ids);

  // Select none on every row would empty the File: the question, and Cancel changes nothing.
  await dialog.getByLabel('Search record IDs', { exact: true }).fill('');
  await dialog.getByRole('button', { name: 'Select none', exact: true }).click();
  const question = page.locator('[data-record-remove-file-dialog]');
  await expect(question).toBeVisible();
  await expect(question.getByRole('heading')).toHaveText('Remove the whole file?');
  await expect(question).toContainText('draft.gb');
  await question.getByRole('button', { name: 'Cancel', exact: true }).click();
  await expect(question).toBeHidden();
  await expect(dialog.locator('[data-record-list-count]')).toHaveText('14 of 25 records drawn');
  await dialog.getByRole('button', { name: 'Close', exact: true }).click();
  await expect(dialog).toBeHidden();

  // After a Session load the records are read on demand (review #992,
  // finding 3): Choose records… reads them, so the list shows their lengths.
  // That read is no upload, so no list waits behind it (D-04, finding 4).
  const saved = await saveSession(page, 'record-list');
  const fresh = await browser.newPage();
  try {
    await openApp(fresh);
    await loadSession(fresh, saved);
    await expect.poll(() => fresh.evaluate(() => window.__GBDRAW_APP__.linearSeqs
      .filter((seq) => window.__GBDRAW_APP__.recordSelection.isDrawn('linear', seq.uid)).length)).toBe(14);
    await expect(fresh.locator('[data-record-list-dialog]')).toHaveCount(0);
    await fresh.locator('[data-linear-source-card]').first().locator('[data-record-list-open]').click();
    const reopened = fresh.locator('[data-record-list-dialog]');
    await expect(reopened.locator('[data-record-list-count]')).toHaveText('14 of 25 records drawn');
    await reopened.getByRole('combobox', { name: 'Sort', exact: true }).selectOption('length-desc');
    await expect(reopened.locator('[data-record-list-row]').first()).toHaveAttribute('data-record-list-row',
      await fresh.evaluate(() => window.__GBDRAW_APP__.linearSeqs.at(-1).uid));
    await expect(reopened.locator('li').first()).toContainText('bp');
    await reopened.getByRole('button', { name: 'Close', exact: true }).click();
    await expect(fresh.locator('[data-record-list-dialog]')).toHaveCount(0);
  } finally {
    await fresh.close();
  }
});

// The list opens on its search field, not on the timing clock of its status
// line, and Escape closes it from there.
test('Choose records opens on its search field and Escape closes it', async ({ page }) => {
  await openLinear(page);
  await uploadLinear(page, 'pair.gb', genbank(['A1', 'A2']));
  await page.locator('[data-linear-source-card]').first().locator('[data-record-list-open]').click();
  const list = page.locator('[data-record-list-dialog]');
  await expect(list.getByLabel('Search record IDs', { exact: true })).toBeFocused();
  await page.keyboard.press('Escape');
  await expect(list).toHaveCount(0);
});

// A help tip stops Escape only while its tooltip is open: on a focused timing
// clock the first Escape closes the tooltip and the next one the dialog, in
// the record chooser and in the File removal dialog of a File with Depth files.
test('Escape on a timing clock closes its tooltip, then the dialog around it', async ({ page }) => {
  test.setTimeout(180_000);
  await openLinear(page);
  await uploadLinear(page, 'pair.gb', genbank(['A1', 'A2']));
  const tooltip = page.locator('[role="tooltip"]:not(.feature-hover-summary)');
  const fileCard = page.locator('[data-linear-source-card]').first();
  await fileCard.locator('[data-record-list-open]').click();
  const list = page.locator('[data-record-list-dialog]');
  await expect(list.getByLabel('Search record IDs', { exact: true })).toBeFocused();
  await page.keyboard.press('Shift+Tab');
  await expect(list.locator('[data-timing-clock] button')).toBeFocused();
  await expect(tooltip).toBeVisible();
  await page.keyboard.press('Escape');
  await expect(tooltip).toHaveCount(0);
  await expect(list).toBeVisible();
  await page.keyboard.press('Escape');
  await expect(list).toHaveCount(0);

  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const depth = ['reference_name\tposition\tdepth', 'A1\t1\t10', 'A1\t90\t20', ''].join('\n');
    app.setLinearDepthFile(app.linearSeqs[0], 0, new File([depth], 'sample.depth.tsv', { type: 'text/plain' }));
  });
  await fileCard.getByRole('button', { name: 'Remove GenBank / DDBJ File', exact: true }).click();
  const removal = page.locator('[data-linear-source-removal-dialog]');
  const clock = removal.locator('[data-timing-clock] button');
  await expect(clock).toBeVisible();
  // The dialog opened from a pointer click: Enter on the focused clock opens its tooltip.
  await clock.focus();
  await page.keyboard.press('Enter');
  await expect(tooltip).toBeVisible();
  await page.keyboard.press('Escape');
  await expect(tooltip).toHaveCount(0);
  await expect(removal).toBeVisible();
  await page.keyboard.press('Escape');
  await expect(removal).toHaveCount(0);
});

test('D-06 Remove File deletes one of two Files, and clears the only File', async ({ page }) => {
  test.setTimeout(180_000);
  await openLinear(page);
  await uploadLinear(page, 'first.gb', genbank(['A1', 'A2']));
  await uploadLinear(page, 'second.gb', genbank(['B1', 'B2']), { newFile: true });
  await expect.poll(() => linearState(page)).toHaveLength(4);
  await openRecords(page, 0);
  await (await drawCheckbox(page, 'A1')).uncheck();
  // The last drawn record of the File asks first and stays checked.
  await (await drawCheckbox(page, 'A2')).click();
  const question = page.locator('[data-record-remove-file-dialog]');
  await expect(question).toContainText('first.gb');
  await question.getByRole('button', { name: 'Remove File', exact: true }).click();
  await expect(question).toBeHidden();
  await expect.poll(() => linearState(page)).toEqual([{ id: 'B1', drawn: true }, { id: 'B2', drawn: true }]);
  // A1 stays OFF only as long as its File: the removal took the whole File.
  await undo(page);
  await expect.poll(() => linearState(page)).toEqual([
    { id: 'A1', drawn: false }, { id: 'A2', drawn: true }, { id: 'B1', drawn: true }, { id: 'B2', drawn: true }
  ]);

  await page.locator('[data-linear-source-card]').nth(1).locator('[data-record-list-open]').click();
  const list = page.locator('[data-record-list-dialog]');
  await list.getByRole('button', { name: 'Select none', exact: true }).click();
  await expect(question).toContainText('second.gb');
  await question.getByRole('button', { name: 'Remove File', exact: true }).click();
  await expect(list).toBeHidden();
  await expect.poll(() => linearState(page)).toEqual([{ id: 'A1', drawn: false }, { id: 'A2', drawn: true }]);
  await openRecords(page, 0);
  await (await drawCheckbox(page, 'A2')).click();
  await question.getByRole('button', { name: 'Remove File', exact: true }).click();
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.map((seq) => Boolean(seq.gb)))).toEqual([false]);
});

test('an OFF card keeps its Definition through Save and Load; Delete settings clears it and Undo restores it', async ({ page, browser }) => {
  test.setTimeout(180_000);
  await openLinear(page);
  await uploadLinear(page, 'pair.gb', genbank(['D1', 'D2']));
  await expect.poll(() => linearState(page)).toHaveLength(2);
  await openRecords(page);
  await (await drawCheckbox(page, 'D2')).uncheck();
  const definition = (await cardOf(page, 'D2')).getByLabel('Organism / strain for sequence 2', { exact: true });
  await definition.fill('Kept while OFF');
  const saved = await saveSession(page, 'off-definition');

  const fresh = await browser.newPage();
  try {
    await openApp(fresh);
    await loadSession(fresh, saved);
    await expect.poll(() => linearState(fresh)).toEqual([{ id: 'D1', drawn: true }, { id: 'D2', drawn: false }]);
    expect(await fresh.evaluate(() => window.__GBDRAW_APP__.linearSeqs[1].definition)).toBe('Kept while OFF');
    await openRecords(fresh);
    const d2 = await cardOf(fresh, 'D2');
    const options = d2.locator('[data-linear-record-options]');
    if (await options.getAttribute('open') === null) await options.locator(':scope > summary').click();
    await d2.getByRole('button', { name: 'Delete settings', exact: true }).click();
    await expect.poll(() => fresh.evaluate(() => window.__GBDRAW_APP__.linearSeqs[1].definition)).toBe('');
    await undo(fresh);
    await expect.poll(() => fresh.evaluate(() => window.__GBDRAW_APP__.linearSeqs[1].definition)).toBe('Kept while OFF');
  } finally {
    await fresh.close();
  }
});

test('Circular draws the ON records in the canvas and as separate diagrams', async ({ page }) => {
  test.setTimeout(300_000);
  await observeRequests(page);
  await openApp(page);
  await page.evaluate((text) => {
    const app = window.__GBDRAW_APP__;
    void app.addCircularSourceFiles([new File([text], 'four.gb', { type: 'text/plain', lastModified: 1 })]);
    Object.assign(app.form, { multi_record_canvas: true, suppress_gc: true, suppress_skew: true, labels_mode: 'none', legend: 'none' });
  }, genbank(['C1', 'C2', 'C3', 'C4']));
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length)).toBe(4);
  await page.locator('[data-record-list-open="circular"]').click();
  const list = page.locator('[data-record-list-dialog]');
  await list.locator('[data-record-list-row$=":1"]').uncheck();
  await list.locator('[data-record-list-row$=":3"]').uncheck();
  await expect(list.locator('[data-record-list-count]')).toHaveText('2 of 4 records drawn');
  await list.getByRole('button', { name: 'Close', exact: true }).click();
  await expect(page.locator('[data-circular-records-drawn]')).toHaveText('2 of 4 records drawn');

  await generateAndWaitForResult(page);
  // Each record's key is its identity in its File card (`<card uid>:<k>`).
  const card = await page.evaluate(async () => (await import('./js/state.js')).state.activeDrawing().circularSources[0].uid);
  expect((await lastRequest(page)).records.map((entry) => entry.recordKey)).toEqual([`${card}:2`, `${card}:4`]);
  expect(await drawnRecordIds(page)).toEqual([['C2', 'C4']]);
  // OV-4371: a warning of the shown Result names its record as the Record Order row does ("#4 (C4)"), not by its
  // place among the drawn records (Python's request index 1).
  const warnOn = (recordIndex, recordId) => page.evaluate(async ([index, id]) => {
    const { state } = await import('./js/state.js');
    const [result] = window.__GBDRAW_APP__.currentResults();
    state.annotationWarnings.value = [{
      code: 'feature_selector_unmatched', setId: 'regions', annotationId: 'row-1', recordIndex: index, recordId: id,
      missingCount: 1, message: 'no feature matches gene=MISSING', resultIndex: 0, resultName: result.name
    }];
  }, [recordIndex, recordId]);
  const notice = page.getByTestId('annotation-resolution-notice').locator('p').nth(1);
  await warnOn(1, 'C4');
  await expect(notice).toHaveText('regions/row-1 · record #4 (C4): no feature matches gene=MISSING');

  await page.locator('[data-record-list-open="circular"]').click();
  await list.locator('[data-record-list-row$=":2"]').uncheck();
  await list.getByRole('button', { name: 'Close', exact: true }).click();
  await page.evaluate(() => { window.__GBDRAW_APP__.form.multi_record_canvas = false; });
  await generateAndWaitForResult(page);
  // All records stays separate diagrams with one ON record (PD-OI-044).
  expect(await drawnRecordIds(page)).toEqual([['C4']]);
  await warnOn(0, 'C4');
  await expect(notice).toHaveText('regions/row-1 · record #4 (C4): no feature matches gene=MISSING');
});

// Review F1: a record's OFF state belongs to the file it was read from.
test('a replaced Linear File and another Circular input draw every record', async ({ page }) => {
  test.setTimeout(180_000);
  await openLinear(page);
  await uploadLinear(page, 'old.gb', genbank(['O1', 'O2', 'O3']));
  await expect.poll(() => linearState(page)).toHaveLength(3);
  await openRecords(page);
  await (await drawCheckbox(page, 'O1')).uncheck();
  await uploadLinear(page, 'new.gb', genbank(['N1', 'N2']));
  await expect.poll(() => linearState(page)).toEqual([{ id: 'N1', drawn: true }, { id: 'N2', drawn: true }]);

  await showDrawing(page, { kind: 'circular' });
  await page.evaluate((text) => {
    const app = window.__GBDRAW_APP__;
    void app.addCircularSourceFiles([new File([text], 'three.gb', { type: 'text/plain', lastModified: 1 })]);
  }, genbank(['G1', 'G2', 'G3']));
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length)).toBe(3);
  await page.locator('[data-record-list-open="circular"]').click();
  await page.locator('[data-record-list-row$=":2"]').uncheck();
  await page.locator('[data-record-list-close]').click();
  await page.getByRole('radio', { name: 'GFF3 + FASTA', exact: true }).first().check();
  await page.getByRole('radio', { name: 'GenBank', exact: true }).first().check();
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length)).toBe(3);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.circularRecordList
    .map(({ identity }) => window.__GBDRAW_APP__.recordSelection.isDrawn('circular', identity))))
    .toEqual([true, true, true]);
});

// Review F4: a Legend rename of a row only an OFF record draws survives a
// Generate that replaced another File (the request carries the rename, so the
// row returns renamed when its record is ON again). OV-3832: so does its color;
// Python reports the row of the OFF record as one the draft did not draw.
test('a Legend rename waits while its record is OFF, also across a source replacement', async ({ page }) => {
  test.setTimeout(300_000);
  await openLinear(page);
  await uploadLinear(page, 'with-trna.gb', genbank(['T1', { id: 'T2', trna: true }]));
  await uploadLinear(page, 'other.gb', genbank(['P1']), { newFile: true });
  await expect.poll(() => linearState(page)).toHaveLength(3);
  await generateAndWaitForResult(page);
  await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const index = app.legendEntries.findIndex((entry) => entry.caption === 'tRNA');
    if (index < 0) throw new Error(`no tRNA row: ${app.legendEntries.map((entry) => entry.caption).join(', ')}`);
    await app.renameLegendEntry(index, 'transfer RNA');
    await app.updateLegendEntryColor(index, '#2a9d8f');
  });
  await openRecords(page);
  await (await drawCheckbox(page, 'T2')).uncheck();
  await generateAndWaitForResult(page);
  await uploadLinear(page, 'other-v2.gb', genbank(['P2']), { index: 2 });
  await generateAndWaitForResult(page);
  await (await drawCheckbox(page, 'T2')).check();
  await generateAndWaitForResult(page);
  const rows = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    return app.legendEntries.map((entry) => ({ caption: entry.caption, color: String(app.legendEntryColor(entry)).toLowerCase() }));
  });
  expect(rows).toContainEqual({ caption: 'transfer RNA', color: '#2a9d8f' });
  expect(rows.map(({ caption }) => caption)).not.toContain('tRNA');
});

// The Auto note of Label Font Size in the sidebar (the field's hint), and the
// label font sizes each Result draws.
const labelFontField = (page) => page.locator('input[aria-label="Label Font Size"]');
const drawnLabelFontSizes = (page) => page.evaluate(() => window.__GBDRAW_APP__.currentResults().map((result) => {
  const svg = new DOMParser().parseFromString(String(result.content || ''), 'image/svg+xml');
  return [...new Set([...svg.querySelectorAll('text[data-label-feature-id]')]
    .map((label) => Number(label.getAttribute('font-size'))))];
}));

// OV-494: the Circular Auto notes and the track slot estimates take the size
// class of the records the request draws (a 30,000 bp and a 90,000 bp record:
// short and long by the 75 kb boundary), not of every record in the file.
test('the Circular Auto notes and slot estimates show the sizes Generate draws for the ON records', async ({ page }) => {
  test.setTimeout(420_000);
  await openApp(page);
  await page.evaluate((text) => {
    const app = window.__GBDRAW_APP__;
    void app.addCircularSourceFiles([new File([text], 'short-long.gb', { type: 'text/plain', lastModified: 1 })]);
    Object.assign(app.form, { multi_record_canvas: true, suppress_gc: true, suppress_skew: true, labels_mode: 'out', legend: 'none' });
  }, genbank([{ id: 'S30', repeats: 10_000 }, { id: 'L90', repeats: 30_000 }]));
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length)).toBe(2);
  const featureWidthNote = () => page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const index = app.adv.circular_track_slots.findIndex((slot) => slot.renderer === 'features');
    return app.circularTrackSlotGeometryAutoText(app.adv.circular_track_slots[index], index, 'width');
  });
  const setLongRecordDrawn = async (drawn) => {
    await page.locator('[data-record-list-open="circular"]').click();
    await page.locator('[data-record-list-row$=":2"]').setChecked(drawn);
    await page.locator('[data-record-list-close]').click();
  };

  // One canvas of both records: every record takes the long sizes; the labels take the larger one where they have room,
  // which only the drawing tells.
  await expect(labelFontField(page)).toHaveAttribute('placeholder', '8 / 14 px (auto)');
  expect(await featureWidthNote()).toBe('≈ 18.5 px (estimate)');

  // The long record OFF: the canvas draws the short record alone.
  await setLongRecordDrawn(false);
  await expect(labelFontField(page)).toHaveAttribute('placeholder', '14 px (auto)');
  expect(await featureWidthNote()).toBe('≈ 37 px (estimate)');
  await generateAndWaitForResult(page);
  expect(await drawnLabelFontSizes(page)).toEqual([[14]]);
  expect(await featureWidthNote()).toBe('37 px (auto)');

  // Separate diagrams of both records: each takes the sizes of its own length.
  await setLongRecordDrawn(true);
  await page.evaluate(() => { window.__GBDRAW_APP__.form.multi_record_canvas = false; });
  await expect(labelFontField(page)).toHaveAttribute('placeholder', 'by length (auto)');
  await generateAndWaitForResult(page);
  // Nobody set a size and the long record's one label has room, so it takes the size with room; the note is that of
  // the shown Result.
  expect(await drawnLabelFontSizes(page)).toEqual([[14], [14]]);
  await expect(labelFontField(page)).toHaveAttribute('placeholder', '14 px (auto)');

  await page.evaluate(() => { window.__GBDRAW_APP__.form.multi_record_canvas = true; });
  await expect(labelFontField(page)).toHaveAttribute('placeholder', '8 / 14 px (auto)');
  await generateAndWaitForResult(page);
  expect(await drawnLabelFontSizes(page)).toEqual([[14]]);
  await expect(labelFontField(page)).toHaveAttribute('placeholder', '14 px (auto)');
});

// OV-512, OV-518: Generate crops the one record to its region before it sizes
// the diagram (a 90,000 bp record cropped to 1..30,000 is drawn short); the
// Auto notes and the slot estimates read the length of the region.
test('a Circular record cropped to a region shows the sizes Generate draws for the region', async ({ page }) => {
  test.setTimeout(420_000);
  await openApp(page);
  await page.evaluate((text) => {
    const app = window.__GBDRAW_APP__;
    void app.addCircularSourceFiles([new File([text], 'long.gb', { type: 'text/plain', lastModified: 1 })]);
    Object.assign(app.form, { multi_record_canvas: false, suppress_gc: true, suppress_skew: true, labels_mode: 'out', legend: 'none',
      circular_region_start: 1, circular_region_end: 30_000 });
  }, genbank([{ id: 'L90', repeats: 30_000 }]));
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length)).toBe(1);
  const featureWidthNote = () => page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const index = app.adv.circular_track_slots.findIndex((slot) => slot.renderer === 'features');
    return app.circularTrackSlotGeometryAutoText(app.adv.circular_track_slots[index], index, 'width');
  });
  await expect(labelFontField(page)).toHaveAttribute('placeholder', '14 px (auto)');
  expect(await featureWidthNote()).toBe('≈ 37 px (estimate)');
  await generateAndWaitForResult(page);
  expect(await drawnLabelFontSizes(page)).toEqual([[14]]);
});

// OV-493: Generate sizes the Linear labels by the records in the label scope
// (a 30,000 bp first record and a 120,000 bp second one: short and long by the
// 100 kb boundary); the note reads the same records.
test('the Linear Label Font Size note shows the size Generate draws for the label scope', async ({ page }) => {
  test.setTimeout(420_000);
  await openLinear(page);
  await uploadLinear(page, 'short.gb', genbank([{ id: 'S30', repeats: 10_000 }]));
  await uploadLinear(page, 'long.gb', genbank([{ id: 'L120', repeats: 40_000 }]), { newFile: true });
  await expect.poll(() => linearState(page)).toHaveLength(2);

  await page.evaluate(() => { window.__GBDRAW_APP__.form.show_labels_linear = 'first'; });
  await expect(labelFontField(page)).toHaveAttribute('placeholder', '24 px (auto)');
  await generateAndWaitForResult(page);
  expect(await drawnLabelFontSizes(page)).toEqual([[24]]);

  await page.evaluate(() => { window.__GBDRAW_APP__.form.show_labels_linear = 'all'; });
  await expect(labelFontField(page)).toHaveAttribute('placeholder', '5 px (auto)');
  await generateAndWaitForResult(page);
  expect(await drawnLabelFontSizes(page)).toEqual([[5]]);
});

