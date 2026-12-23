// Linear adds input files the way Circular does (Owner F3=B, 2026-12-24): the
// shared Add files zone below the Linear File list takes several files in one
// pick or drop, one File card per file in the order given (a GFF3 + FASTA
// pair by file-name stem), in one History step. The blank File 1 a new Linear
// drawing starts with is the empty list: the first added file takes its place.
// A dropped folder adds its own files of the chosen input type, top level
// only, in natural name order, at the folder's place in the drop; its
// subfolders and files of another kind are skipped and counted in one status
// line under the zone (cleared at the next pick or drop), dotfiles silently.
// The folder drop is the shared uploader's, so Circular takes it too.
// Chromium hands a script no real directory entry, so the drop below carries a
// fake FileSystemDirectoryEntry; tests/web/dropped-files.test.mjs tests the
// walker itself.
const { test, expect } = require('@playwright/test');
const path = require('node:path');
const { readFile } = require('node:fs/promises');
const { openApp, evaluateWithRetainedPromise } = require('./helpers/app-lifecycle.cjs');
const { showDrawing } = require('./helpers/drawing-bar.cjs');

const INPUTS = path.resolve('tests/test_inputs');
const BGC = ['BGC0000711.gbk', 'BGC0000708.gbk', 'BGC0000709.gbk'].map((name) => path.join(INPUTS, name));
const small = path.resolve('tests/fixtures/feature_location_search.gb');

const cards = (page, mode) => page.locator(`[data-${mode}-source-card]`);
const cardNames = (page, mode) => cards(page, mode).locator('summary')
  .evaluateAll((summaries) => summaries.map((summary) => summary.getAttribute('aria-label')));
// The zone by its accessible name (the visible label, circular-multi-file D-158) in the input section of the
// shown drawing; only one mode's inputs are in the page at a time.
const addZone = (page, name = 'Add GenBank/DDBJ files') => page.locator('[data-setting=inputs]')
  .getByRole('button', { name, exact: true });
const undoCount = (page) => page.evaluate(() => window.__GBDRAW_HISTORY__.getUndoCount());

const openLinear = async (page) => {
  await openApp(page);
  await showDrawing(page, { kind: 'linear' });
  // A new Linear drawing starts with one blank File.
  await expect(cards(page, 'linear')).toHaveCount(1);
};

test('Linear Add files: one pick of three GenBank files is three File cards in pick order, in place of the blank File 1', async ({ page }) => {
  test.setTimeout(300_000);
  await openLinear(page);
  const zone = addZone(page);
  await expect(zone).toBeVisible();
  // The zone sits below the File list.
  const listBottom = await page.locator('[data-linear-record-list]').evaluate((list) => list.getBoundingClientRect().bottom);
  expect((await zone.boundingBox()).y).toBeGreaterThanOrEqual(listBottom);
  const undoBefore = await undoCount(page);
  await zone.locator('input[type=file]').setInputFiles(BGC);
  await expect.poll(() => cardNames(page, 'linear')).toEqual([
    'File 1: BGC0000711.gbk', 'File 2: BGC0000708.gbk', 'File 3: BGC0000709.gbk'
  ]);
  // One pick is one History step; Undo brings back the blank File 1.
  expect(await undoCount(page)).toBe(undoBefore + 1);
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.undo());
  await expect.poll(() => cardNames(page, 'linear')).toEqual(['File 1: No file']);
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.redo());
  await expect(cards(page, 'linear')).toHaveCount(3);
  // A later pick appends after the last File.
  await zone.locator('input[type=file]').setInputFiles(small);
  await expect.poll(() => cardNames(page, 'linear')).toEqual([
    'File 1: BGC0000711.gbk', 'File 2: BGC0000708.gbk', 'File 3: BGC0000709.gbk', 'File 4: feature_location_search.gb'
  ]);
});

test('Linear Add files: one pick of GFF3 and FASTA files pairs them by file-name stem', async ({ page }) => {
  test.setTimeout(300_000);
  await openLinear(page);
  await page.getByLabel('GFF3 + FASTA', { exact: true }).check();
  const zone = addZone(page, 'Add GFF3 and FASTA files');
  await expect(zone).toBeVisible();
  const gff = await readFile(path.join(INPUTS, 'NC_013668.gff3'));
  const fasta = await readFile(path.join(INPUTS, 'NC_013668.fasta'));
  await zone.locator('input[type=file]').setInputFiles([
    { name: 'NC_013668.fasta', mimeType: 'text/plain', buffer: fasta },
    { name: 'NC_013668.gff3', mimeType: 'text/plain', buffer: gff }
  ]);
  await expect.poll(() => cardNames(page, 'linear')).toEqual(['File 1: NC_013668.gff3 + NC_013668.fasta']);
});

// A drop of one folder and one loose file, as Chromium hands it over: `files` lists the folder as an empty
// pseudo-file next to the loose file, and each item gives its entry. The folder's entries come in batches.
const dropFolder = (zone, folderFiles, looseFile) => zone.evaluate((element, { folder, loose }) => {
  const asFile = ([name, text]) => new File([text], name, { type: 'text/plain' });
  const fileEntry = (file) => ({ isFile: true, isDirectory: false, name: file.name, file: (resolve) => resolve(file) });
  const dirEntry = (name, batches) => ({
    isFile: false,
    isDirectory: true,
    name,
    createReader() {
      let next = 0;
      return { readEntries: (resolve) => { const batch = batches[next] || []; next += 1; setTimeout(() => resolve(batch), 0); } };
    }
  });
  const [isolate10, notes, dsStore, isolate2, reads, isolate1] = folder.map(asFile);
  const strains = dirEntry('strains', [
    [fileEntry(isolate10), fileEntry(notes), fileEntry(dsStore)],
    [dirEntry('raw', [[fileEntry(asFile(['inner.gbk', 'LOCUS']))]]), fileEntry(isolate2), fileEntry(reads)],
    [fileEntry(isolate1)]
  ]);
  const folderPseudoFile = new File([], 'strains');
  const looseFile = asFile(loose);
  const transfer = {
    types: ['Files'],
    dropEffect: 'none',
    effectAllowed: 'all',
    files: [folderPseudoFile, looseFile],
    items: [
      { kind: 'file', type: '', getAsFile: () => folderPseudoFile, webkitGetAsEntry: () => strains },
      { kind: 'file', type: 'text/plain', getAsFile: () => looseFile, webkitGetAsEntry: () => fileEntry(looseFile) }
    ]
  };
  for (const type of ['dragover', 'drop']) {
    const event = new Event(type, { bubbles: true, cancelable: true });
    Object.defineProperty(event, 'dataTransfer', { value: transfer });
    element.dispatchEvent(event);
  }
}, { folder: folderFiles, loose: looseFile });

for (const mode of ['circular', 'linear']) {
  test(`${mode} Add files: a dropped folder adds its GenBank files in name order and says what it skipped`, async ({ page }) => {
    test.setTimeout(300_000);
    if (mode === 'linear') await openLinear(page);
    else await openApp(page);
    const zone = addZone(page);
    await expect(zone).toBeVisible();
    const text = (file) => readFile(file, 'utf8');
    const folder = [
      ['isolate10.gbk', await text(BGC[0])],
      ['notes.txt', 'not a record'],
      ['.DS_Store', ''],
      ['isolate2.gbk', await text(BGC[2])],
      ['reads.fasta', '>r1\nACGT\n'],
      ['isolate1.gbk', await text(BGC[1])]
    ];
    await dropFolder(zone, folder, [path.basename(small), await text(small)]);
    // The folder's GenBank files in natural name order at the folder's place, then the loose file; the
    // folder's pseudo-file, its subfolder, notes.txt, reads.fasta and .DS_Store make no card.
    await expect.poll(() => cardNames(page, mode)).toEqual([
      'File 1: isolate1.gbk', 'File 2: isolate2.gbk', 'File 3: isolate10.gbk', 'File 4: feature_location_search.gb'
    ]);
    // One status line under the zone counts the subfolder and the two files of another kind (not .DS_Store).
    const skipped = page.locator('[data-setting=inputs] [data-file-drop-skipped]');
    await expect(skipped).toHaveCount(1);
    await expect(skipped).toHaveAttribute('role', 'status');
    await expect(skipped).toContainText(/\b3\b/);
    await expect(skipped).not.toContainText('.DS_Store');
    // The next pick clears it.
    await zone.locator('input[type=file]').setInputFiles(path.join(INPUTS, 'NC_013668.gff3'));
    await expect(skipped).toHaveCount(0);
  });
}
