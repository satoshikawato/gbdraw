const { test, expect } = require('@playwright/test');
const { execFile } = require('node:child_process');
const { promisify } = require('node:util');
const path = require('node:path');
const { readFile } = require('node:fs/promises');
const { openApp, evaluateWithRetainedPromise } = require('./helpers/app-lifecycle.cjs');
const { circularFileInput } = require('./helpers/circular-inputs.cjs');

// The Circular input is a list of File cards in the shell the Linear File
// cards use (circular-multi-file D-01, D-10): no card and the Add files zone
// while there is no file; a pick or a drop of several files on the zone adds a
// card per file (a GFF3 + FASTA pair by file-name stem) in one History step;
// each card has Replace, its moves and Remove, which asks first. The pure parts
// are in tests/web/circular-file-card-list.test.mjs.
const FIXTURES = path.resolve('tests/fixtures');
const twoRecords = path.join(FIXTURES, 'web_batch_two_records.gb');
const mito = path.join(FIXTURES, 'sessions', 'cli-web-mito.gb');
const small = path.join(FIXTURES, 'feature_location_search.gb');
const regex = path.join(FIXTURES, 'regex_rules.gb');

const cards = (page) => page.locator('[data-circular-source-card]');
const addZone = (page) => page.locator('[data-circular-file-add]');
const cardNames = (page) => cards(page).locator('summary').evaluateAll((summaries) => summaries.map((summary) => summary.getAttribute('aria-label')));

test('Circular File cards: empty state, add, replace, move, and remove with its dialog', async ({ page }) => {
  test.setTimeout(300_000);
  await openApp(page);
  const section = page.locator('[data-setting=inputs]');
  // Empty: no card, the Add files zone, no input Generate can read.
  await expect(cards(page)).toHaveCount(0);
  await expect(section.getByRole('button', { name: 'Add GenBank/DDBJ files' })).toBeVisible();
  expect(await page.evaluate(() => window.__GBDRAW_APP__.shownInputComplete('circular'))).toBe(false);

  await section.locator('input[type=file]').first().setInputFiles(small);
  await expect(cards(page)).toHaveCount(1);
  for (const file of [twoRecords, mito]) await addZone(page).locator('input[type=file]').setInputFiles(file);
  await expect.poll(() => cardNames(page)).toEqual([
    'File 1: feature_location_search.gb', 'File 2: web_batch_two_records.gb', 'File 3: cli-web-mito.gb'
  ]);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.shownInputComplete('circular'))).toBe(true);
  // A card shows folded with its file chip; once read, the open card says what it holds.
  await expect(page.locator('[data-circular-discovery-status]')).toContainText('4 source records inspected', { timeout: 180_000 });
  const second = cards(page).nth(1);
  await expect(second.locator('.file-card-chip')).toHaveText('web_batch_two_records.gb');
  await second.locator('summary').click({ position: { x: 8, y: 8 } });
  await expect(second.locator('[data-circular-file-records]')).toHaveText(/^2 records · [\d,]+ bp$/);
  // The Topology card names its file and, for a file of several records, its #k.
  await expect(page.locator('[data-record-rotation]').nth(2)).toContainText('web_batch_two_records.gb #2');

  // Replace: the open card's slot takes another file; the card keeps its place.
  await expect(second.getByRole('button', { name: 'Replace GenBank/DDBJ File' })).toBeVisible();
  await second.locator('input[type=file]').setInputFiles(regex);
  await expect.poll(() => cardNames(page)).toEqual([
    'File 1: feature_location_search.gb', 'File 2: regex_rules.gb', 'File 3: cli-web-mito.gb'
  ]);

  // Move File 3 up; File 1 cannot move up.
  await expect(cards(page).nth(0).getByRole('button', { name: 'Move File 1 up' })).toBeDisabled();
  await cards(page).nth(2).getByRole('button', { name: 'Move File 3 up' }).click();
  await expect.poll(() => cardNames(page)).toEqual([
    'File 1: feature_location_search.gb', 'File 2: cli-web-mito.gb', 'File 3: regex_rules.gb'
  ]);

  // Remove asks first; Cancel keeps the card, Remove file removes it.
  await cards(page).nth(1).getByRole('button', { name: 'Remove File 2' }).click();
  const dialog = page.locator('[data-circular-source-removal-dialog] [role=dialog]');
  await expect(dialog).toContainText('Remove cli-web-mito.gb?');
  await dialog.getByRole('button', { name: 'Cancel' }).click();
  await expect(dialog).toHaveCount(0);
  await expect(cards(page)).toHaveCount(3);
  await cards(page).nth(1).getByRole('button', { name: 'Remove File 2' }).click();
  await dialog.getByRole('button', { name: 'Remove file' }).click();
  await expect.poll(() => cardNames(page)).toEqual(['File 1: feature_location_search.gb', 'File 2: regex_rules.gb']);
  // The removal is one History step.
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.undo());
  await expect.poll(() => cardNames(page)).toEqual([
    'File 1: feature_location_search.gb', 'File 2: cli-web-mito.gb', 'File 3: regex_rules.gb'
  ]);

  // Choose records… groups the records by file.
  await page.locator('[data-record-list-open=circular]').click();
  await expect(page.locator('[data-record-list-group]')).toHaveText([
    'feature_location_search.gb', 'cli-web-mito.gb', 'regex_rules.gb'
  ]);
});

// D-07: one drop of three GenBank files is three cards in the order dropped and one History step; one pick of
// GFF3 and FASTA files pairs them by file-name stem, an unpaired GFF3 shows its empty FASTA slot; the zone keeps
// the focus (OV-2962); a FASTA among GenBank files fails its own card and the read error names it.
test('Add files: a drop of several files is one card each and one undo; GFF3 + FASTA pairs by stem', async ({ page }) => {
  test.setTimeout(300_000);
  await openApp(page);
  // D-158: the name is the visible label; the second line is its description.
  const zone = addZone(page).getByRole('button', { name: 'Add GenBank/DDBJ files', exact: true });
  await expect(zone).toContainText('Add GenBank/DDBJ files');
  await expect(zone).toHaveAccessibleDescription('Choose several, or drop files or a folder here.');
  const dropped = await page.evaluateHandle((files) => {
    const transfer = new DataTransfer();
    files.forEach(([name, text]) => transfer.items.add(new File([text], name, { type: 'text/plain' })));
    return transfer;
  }, await Promise.all([small, twoRecords, mito].map(async (file) => [path.basename(file), await readFile(file, 'utf8')])));
  const undoBefore = await page.evaluate(() => window.__GBDRAW_HISTORY__.getUndoCount());
  await zone.dispatchEvent('dragover', { dataTransfer: dropped });
  await expect(zone).toHaveClass(/drag-over/);
  await zone.dispatchEvent('drop', { dataTransfer: dropped });
  await expect.poll(() => cardNames(page)).toEqual([
    'File 1: feature_location_search.gb', 'File 2: web_batch_two_records.gb', 'File 3: cli-web-mito.gb'
  ]);
  await expect(zone).not.toHaveClass(/drag-over/);
  await expect(page.locator('[data-circular-discovery-status]')).toContainText('4 source records inspected', { timeout: 180_000 });
  expect(await page.evaluate(() => window.__GBDRAW_HISTORY__.getUndoCount())).toBe(undoBefore + 1);
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.undo());
  await expect(cards(page)).toHaveCount(0);
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.redo());
  await expect(cards(page)).toHaveCount(3);

  // A FASTA picked as GenBank fails its own card; the other cards still list and the error names the file.
  await addZone(page).locator('input[type=file]').setInputFiles('tests/test_inputs/NC_013668.fasta');
  await expect(page.locator('[data-circular-discovery-status]')).toContainText('NC_013668.fasta: No records were found.', { timeout: 180_000 });
  await expect(cards(page).nth(3).locator('.file-card-chip.failed')).toHaveText('NC_013668.fasta');
  await expect(cards(page).locator('.file-card-chip:not(.failed)')).toHaveCount(3);

  // GFF3 + FASTA: one pick pairs by stem; the unpaired GFF3 shows open with its empty FASTA slot.
  for (let n = 4; n > 0; n -= 1) {
    await cards(page).first().getByRole('button', { name: 'Remove File 1' }).click();
    await page.locator('[data-circular-source-removal-dialog] [role=dialog]').getByRole('button', { name: 'Remove file' }).click();
    await expect(cards(page)).toHaveCount(n - 1);
  }
  await page.getByLabel('GFF3 + FASTA', { exact: true }).check();
  const gffZone = addZone(page).getByRole('button', { name: 'Add GFF3 and FASTA files' });
  await gffZone.focus();
  const gff = await readFile('tests/test_inputs/NC_013668.gff3');
  const fasta = await readFile('tests/test_inputs/NC_013668.fasta');
  await addZone(page).locator('input[type=file]').setInputFiles([
    { name: 'NC_013668.fasta', mimeType: 'text/plain', buffer: fasta },
    { name: 'NC_013668.gff3', mimeType: 'text/plain', buffer: gff },
    { name: 'NC_013668-reannotated.gff3', mimeType: 'text/plain', buffer: gff }
  ]);
  await expect.poll(() => cardNames(page)).toEqual([
    'File 1: NC_013668.gff3 + NC_013668.fasta', 'File 2: NC_013668-reannotated.gff3 + no FASTA'
  ]);
  // OV-3099: no card's records are read while File 2 waits for its FASTA; the Source records line says so.
  await expect(page.locator('[data-circular-discovery-status]'))
    .toHaveText('File 2 needs its FASTA file before the records can be inspected.');
  await expect(cards(page).nth(1).locator('[data-circular-source-fold]')).toHaveAttribute('open', '');
  await expect(cards(page).nth(1).getByRole('button', { name: 'Choose FASTA File', exact: true })).toBeVisible();
  // The empty slot shows only its prompt: no ready check and no drop hint (only the Add files zone has those).
  const emptyFasta = cards(page).nth(1).getByRole('button', { name: 'Choose FASTA File', exact: true });
  await expect(emptyFasta).toHaveText('Choose FASTA File');
  await expect(emptyFasta.locator('.ph-check-circle')).toHaveCount(0);
  await expect(gffZone).toBeFocused();
});

// OV-2840: a CLI Session of several --gbk files shows one card per file, each named after its own file.
test('a CLI Session of several --gbk files loads as one File card per file', async ({ page }, testInfo) => {
  test.setTimeout(600_000);
  const output = testInfo.outputPath('cli.gbdraw');
  await promisify(execFile)('python', ['-m', 'gbdraw.cli', 'circular', '--gbk', twoRecords, mito, small,
    '--multi_record_canvas', '-o', testInfo.outputPath('cli'), '--session_output', output],
  { cwd: testInfo.outputDir, env: { ...process.env, PYTHONPATH: process.cwd() }, timeout: 300_000 });
  page.on('dialog', (dialog) => dialog.accept());
  await openApp(page);
  await page.locator('input[accept*=".gbdraw"]').setInputFiles(output);
  await expect.poll(() => page.evaluate(() => !window.__GBDRAW_APP__.sessionImportPending), { timeout: 180_000 }).toBe(true);
  await expect.poll(() => cardNames(page)).toEqual([
    'File 1: web_batch_two_records.gb', 'File 2: cli-web-mito.gb', 'File 3: feature_location_search.gb'
  ]);
  await expect(cards(page).locator('.file-card-chip')).toHaveText([
    'web_batch_two_records.gb', 'cli-web-mito.gb', 'feature_location_search.gb'
  ]);
});

// OV-2318: a Replace on the card's file control (its own History step, which ends while the new file is read) asks
// before the Depth files of the records past the new file's last one leave, naming them: Cancel keeps the file,
// Replace file is one Undo step. A file with the same records replaces at once and keeps every Depth file.
test('the card\'s file control asks before a Replace removes Depth files, and replaces a file of the same records at once', async ({ page }) => {
  test.setTimeout(300_000);
  await openApp(page, { waitForPalette: false });
  const both = await readFile(twoRecords, 'utf8');
  const onlyA = `${both.slice(0, both.indexOf('//\n') + 3)}`;
  const gb = (name, text) => ({ name, mimeType: 'text/plain', buffer: Buffer.from(text) });
  await circularFileInput(page).setInputFiles(gb('ab.gb', both));
  await expect.poll(() => page.evaluate(async () => (await import('./js/state.js')).state.activeDrawing().circularRecordList.value
    .map((record) => record.record_id)), { timeout: 60_000 }).toEqual(['TESTA', 'TESTB']);
  const depthRows = () => page.evaluate(async () => ((await import('./js/state.js')).state.activeDrawing().files.c_depth ?? [])
    .map((row) => row.map((ref) => (ref ? ref.name : null))));
  await page.evaluate(async () => {
    const { state } = await import('./js/state.js');
    const { bindDrawingInputFileTree } = await import('./js/services/drawing/inputs.js');
    const depth = (name) => state.inputFiles.registerFile(new File(['reference_name\tposition\tdepth\n'], name));
    bindDrawingInputFileTree(state.inputFiles, state.activeDrawing().slices.inputs, 'c_depth', [[depth('a.tsv'), null], [null, depth('b.tsv')]]);
  });
  const dialog = page.locator('[data-choice-prompt]');
  await circularFileInput(page).setInputFiles(gb('a.gb', onlyA));
  await expect(dialog).toContainText('Replace the file and remove Depth files?');
  await expect(dialog.locator('li')).toHaveText(['#2 TESTB: b.tsv']);
  await dialog.getByRole('button', { name: 'Cancel' }).click();
  await expect(dialog).toHaveCount(0);
  await expect.poll(() => cardNames(page)).toEqual(['File 1: ab.gb']);
  expect(await depthRows()).toEqual([['a.tsv', null], [null, 'b.tsv']]);

  await circularFileInput(page).setInputFiles(gb('a.gb', onlyA));
  await dialog.getByRole('button', { name: 'Replace file' }).click();
  await expect.poll(() => cardNames(page)).toEqual(['File 1: a.gb']);
  await expect.poll(depthRows).toEqual([['a.tsv', null]]);
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.undo());
  await expect.poll(() => cardNames(page)).toEqual(['File 1: ab.gb']);
  await expect.poll(depthRows).toEqual([['a.tsv', null], [null, 'b.tsv']]);

  await circularFileInput(page).setInputFiles(gb('ab2.gb', both));
  await expect.poll(() => cardNames(page)).toEqual(['File 1: ab2.gb']);
  await expect(dialog).toHaveCount(0);
  expect(await depthRows()).toEqual([['a.tsv', null], [null, 'b.tsv']]);
});

// OV-4589: at the narrowest left pane a record's title on its Topology and display start card is cut in the middle, as
// a folded File chip cuts a file name (`fileNameEnd` in app/file-card.js): the end of each ID shows whole, so records
// whose IDs share a long start (BGC0000708, BGC0000709) stay apart, and the place beside it is not overlapped. The
// whole ID stays in what the topology checkbox describes and in the tooltip.
test('at the narrowest pane a cut record title keeps its end, so records stay apart (OV-4589)', async ({ page }) => {
  test.setTimeout(300_000);
  await openApp(page);
  await page.evaluate(() => { window.__GBDRAW_APP__.sidebarWidth = 240; });
  await addZone(page).locator('input[type=file]').setInputFiles(['BGC0000708.gbk', 'BGC0000709.gbk']
    .map((name) => path.resolve('tests/test_inputs', name)));
  const rows = page.locator('[data-record-rotation]');
  await expect(rows).toHaveCount(2, { timeout: 180_000 });
  // The record title of a card: the cut text its topology checkbox describes.
  const titleOf = (row) => row.evaluateHandle((card) => document.getElementById(
    card.querySelector('input[type=checkbox]').getAttribute('aria-describedby').split(/\s+/)[0]));
  for (const [index, id] of ['BGC0000708', 'BGC0000709'].entries()) {
    const title = await titleOf(rows.nth(index));
    const shown = await title.evaluate((element) => {
      // Each character of the ID as drawn: whether a box that clips it (its own, or one it sits in up to the title)
      // shows it whole.
      const characters = [];
      const walker = document.createTreeWalker(element, NodeFilter.SHOW_TEXT);
      for (let text = walker.nextNode(); text; text = walker.nextNode()) {
        for (let offset = 0; offset < text.data.length; offset += 1) {
          const range = document.createRange();
          range.setStart(text, offset);
          range.setEnd(text, offset + 1);
          const box = range.getBoundingClientRect();
          let visible = true;
          for (let clip = text.parentElement; clip; clip = clip === element ? null : clip.parentElement) {
            if (getComputedStyle(clip).overflowX === 'visible') continue;
            const room = clip.getBoundingClientRect();
            if (box.left < room.left - 0.5 || box.right > room.right + 0.5) visible = false;
          }
          characters.push({ char: text.data[offset], visible });
        }
      }
      const whole = document.createRange();
      whole.selectNodeContents(element);
      const place = element.nextElementSibling.getBoundingClientRect();
      return {
        text: characters.map(({ char }) => char).join(''),
        cut: characters.some(({ visible }) => !visible),
        endShown: characters.slice(-4).every(({ visible }) => visible),
        clearOfPlace: element.getBoundingClientRect().right <= place.left + 0.5
      };
    });
    expect(shown.text, 'the title holds the whole ID').toBe(id);
    expect(shown.cut, `${id} is cut at the narrowest pane`).toBe(true);
    expect(shown.endShown, `${id} shows its last four characters whole`).toBe(true);
    expect(shown.clearOfPlace, `${id} does not run under its place`).toBe(true);
    await title.hover();
    await expect(page.locator('.ui-tooltip'), `the pointer on ${id} shows it whole`).toHaveText(id);
    await page.mouse.move(0, 0);
  }
});
