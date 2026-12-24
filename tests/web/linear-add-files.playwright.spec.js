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
const { openApp, evaluateWithRetainedPromise, waitForAppShell } = require('./helpers/app-lifecycle.cjs');
const { newDrawingFromMenu, showDrawing, shownDrawing } = require('./helpers/drawing-bar.cjs');
const { linearFileAdd } = require('./helpers/linear-inputs.cjs');

const INPUTS = path.resolve('tests/test_inputs');
const BGC = ['BGC0000711.gbk', 'BGC0000708.gbk', 'BGC0000709.gbk'].map((name) => path.join(INPUTS, name));
const small = path.resolve('tests/fixtures/feature_location_search.gb');

const cards = (page, mode) => page.locator(`[data-${mode}-source-card]`);
// Each card's own header line: the summary of its fold, not those of the sections inside the card.
const cardNames = (page, mode) => cards(page, mode).locator(`[data-${mode}-source-fold] > summary`)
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
  await linearFileAdd(page).setInputFiles(BGC);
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
  await linearFileAdd(page).setInputFiles(small);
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
  await linearFileAdd(page).setInputFiles([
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
    await (mode === 'linear' ? linearFileAdd(page) : zone.locator('input[type=file]')).setInputFiles(path.join(INPUTS, 'NC_013668.gff3'));
    await expect(skipped).toHaveCount(0);
  });
}

// The uploader's other folder-drop branches, on the Circular zone: a folder that cannot be read, a folder file of the
// zone's kind that cannot be read (D-22) and a folder with none of the zone's files each say so in the one line, and another input type's zone clears it; a drop made while a
// folder is still being read adds after that folder's files (drops add in drop order), also a script-made drop whose
// items give no entry, and that drop clears the line.
test('circular Add files: an unread or empty folder says so; drops add in drop order', async ({ page }) => {
  test.setTimeout(300_000);
  await openApp(page);
  const zone = addZone(page);
  await expect(zone).toBeVisible();
  // A folder whose list cannot be read, a folder whose one GenBank file cannot be read, and a folder with only a
  // dotfile and no GenBank file.
  await zone.evaluate((element) => {
    const once = (entries) => { let read = false; return (resolve) => { const batch = read ? [] : entries; read = true; resolve(batch); }; };
    const folder = (name, readEntries) => ({ isFile: false, isDirectory: true, name, createReader: () => ({ readEntries }) });
    const dotfile = { isFile: true, isDirectory: false, name: '.DS_Store', file: (resolve) => resolve(new File([''], '.DS_Store')) };
    const broken = { isFile: true, isDirectory: false, name: 'broken.gbk', file: (resolve, reject) => reject(new DOMException('gone', 'NotFoundError')) };
    const unread = folder('locked', (resolve, reject) => reject(new DOMException('not readable', 'NotReadableError')));
    const unreadFile = folder('broken', once([broken]));
    const empty = folder('empty', once([dotfile]));
    const pseudo = (name) => new File([], name);
    const event = new Event('drop', { bubbles: true, cancelable: true });
    Object.defineProperty(event, 'dataTransfer', {
      value: {
        types: ['Files'],
        files: [pseudo('locked'), pseudo('broken'), pseudo('empty')],
        items: [unread, unreadFile, empty].map((entry) => ({ kind: 'file', type: '', getAsFile: () => pseudo(entry.name), webkitGetAsEntry: () => entry }))
      }
    });
    element.dispatchEvent(event);
  });
  const line = page.locator('[data-setting=inputs] [data-file-drop-skipped]');
  // The unreadable file has its own sentence, not the skip's "only … at the top level" reason (D-22).
  await expect(line).toHaveText('The dropped folder could not be read. 1 file could not be read. No GenBank/DDBJ files at the top level of the dropped folder.');
  await expect(line).toHaveAttribute('role', 'status');
  await expect(zone).toHaveAccessibleDescription(/could not be read/);
  await expect(cards(page, 'circular')).toHaveCount(0);
  // Another input type's zone names other files: the line goes.
  await page.locator('[data-setting=inputs]').getByLabel('GFF3 + FASTA', { exact: true }).check();
  await expect(line).toHaveCount(0);
  await page.locator('[data-setting=inputs]').getByLabel('GenBank', { exact: true }).check();
  await expect(zone).toBeVisible();

  const genbank = await readFile(BGC[1], 'utf8');
  const looseText = await readFile(small, 'utf8');
  await zone.evaluate((element, { genbank: folderText, loose }) => {
    const drop = (transfer) => {
      const event = new Event('drop', { bubbles: true, cancelable: true });
      Object.defineProperty(event, 'dataTransfer', { value: transfer });
      element.dispatchEvent(event);
    };
    const file = new File([folderText], 'isolate1.gbk', { type: 'text/plain' });
    const entry = { isFile: true, isDirectory: false, name: file.name, file: (resolve) => resolve(file) };
    // The folder's entries come late, after the second drop below has been made.
    const folder = {
      isFile: false,
      isDirectory: true,
      name: 'strains',
      createReader() {
        let read = false;
        return { readEntries: (resolve) => { const batch = read ? [] : [entry]; read = true; setTimeout(() => resolve(batch), 200); } };
      }
    };
    const pseudoFile = new File([], 'strains');
    drop({ types: ['Files'], files: [pseudoFile], items: [{ kind: 'file', type: '', getAsFile: () => pseudoFile, webkitGetAsEntry: () => folder }] });
    // A drop a script makes: its items give no entry, so the File itself is added.
    const transfer = new DataTransfer();
    transfer.items.add(new File([loose], 'feature_location_search.gb', { type: 'text/plain' }));
    drop(transfer);
  }, { genbank, loose: looseText });
  await expect.poll(() => cardNames(page, 'circular')).toEqual(['File 1: isolate1.gbk', 'File 2: feature_location_search.gb']);
  await expect(line).toHaveCount(0);
});

// Drops on the zone a folder holding isolate1.gbk whose list comes only when the test calls window.__releaseFolder().
const dropHeldFolder = async (page, zone) => {
  const genbank = await readFile(BGC[1], 'utf8');
  await zone.evaluate((element, folderText) => {
    delete window.__releaseFolder;
    const file = new File([folderText], 'isolate1.gbk', { type: 'text/plain' });
    const entry = { isFile: true, isDirectory: false, name: file.name, file: (resolve) => resolve(file) };
    // The folder's list comes only when the test lets it, after the second drawing shows.
    const folder = {
      isFile: false,
      isDirectory: true,
      name: 'strains',
      createReader() {
        let read = false;
        return {
          readEntries: (resolve) => {
            if (read) { resolve([]); return; }
            read = true;
            window.__releaseFolder = () => resolve([entry]);
          }
        };
      }
    };
    const pseudoFile = new File([], 'strains');
    const event = new Event('drop', { bubbles: true, cancelable: true });
    Object.defineProperty(event, 'dataTransfer', {
      value: { types: ['Files'], files: [pseudoFile], items: [{ kind: 'file', type: '', getAsFile: () => pseudoFile, webkitGetAsEntry: () => folder }] }
    });
    element.dispatchEvent(event);
  }, genbank);
  await expect.poll(() => page.evaluate(() => typeof window.__releaseFolder)).toBe('function');
};

// A drop belongs to the drawing whose zone received it (D-14): a folder still being read when another drawing of the
// same mode shows adds nothing to either drawing, and the zone's one line says so; showing the first drawing again
// clears it.
test('circular Add files: a folder dropped on one drawing and read after another shows adds nothing and says so', async ({ page }) => {
  test.setTimeout(300_000);
  await openApp(page);
  const first = (await shownDrawing(page)).id;
  const zone = addZone(page);
  await expect(zone).toBeVisible();
  await dropHeldFolder(page, zone);
  // History is per drawing: neither drawing gets an Add File step.
  const addSteps = () => page.evaluate(() => window.__GBDRAW_HISTORY__.timeline().undo.filter((step) => step.label === 'Add File').length);
  const firstAdds = await addSteps();
  const second = await newDrawingFromMenu(page, 'circular');
  expect(second).not.toBe(first);
  await expect(zone).toBeVisible();
  const secondUndo = await undoCount(page);
  await page.evaluate(() => window.__releaseFolder());
  const line = page.locator('[data-setting=inputs] [data-file-drop-skipped]');
  await expect(line).toHaveText('Nothing was added: the drop was on another drawing.');
  await expect(line).toHaveAttribute('role', 'status');
  await expect(cards(page, 'circular')).toHaveCount(0);
  expect(await undoCount(page)).toBe(secondUndo);
  await showDrawing(page, { id: first });
  await expect(line).toHaveCount(0);
  await expect(cards(page, 'circular')).toHaveCount(0);
  expect(await addSteps()).toBe(firstAdds);
});

// The drop's drawing is the drawing object, not its id (D-19): a drawing made after the drop under the same id is
// another drawing, so a folder read after it shows adds nothing; showing another drawing and the drop's drawing again
// before the read ends still adds to the drop's drawing.
test('circular Add files: a folder read after a new drawing took the drop\'s drawing id adds nothing', async ({ page }) => {
  test.setTimeout(300_000);
  await openApp(page);
  const first = (await shownDrawing(page)).id;
  const zone = addZone(page);
  await expect(zone).toBeVisible();
  const line = page.locator('[data-setting=inputs] [data-file-drop-skipped]');
  // Shown again before the read ends: the files go to the drop's drawing.
  await dropHeldFolder(page, zone);
  const second = await newDrawingFromMenu(page, 'circular');
  await showDrawing(page, { id: first });
  await page.evaluate(() => window.__releaseFolder());
  await expect.poll(() => cardNames(page, 'circular')).toEqual(['File 1: isolate1.gbk']);
  // Dropped on the second drawing, which is deleted; a new drawing gets its id before the read ends.
  await showDrawing(page, { id: second });
  await expect(zone).toBeVisible();
  await dropHeldFolder(page, zone);
  expect((await page.evaluate((id) => window.__GBDRAW_APP__.drawingList.deleteDrawing(id), second)).status).toBe('ok');
  expect(await newDrawingFromMenu(page, 'circular')).toBe(second);
  await expect(zone).toBeVisible();
  const undoBefore = await undoCount(page);
  await page.evaluate(() => window.__releaseFolder());
  await expect(line).toHaveText('Nothing was added: the drop was on another drawing.');
  await expect(cards(page, 'circular')).toHaveCount(0);
  expect(await undoCount(page)).toBe(undoBefore);
});

// The zone offers this Session's files of its kind also while cards show, and a choice is a new card (D-07).
test('circular Add files: the zone offers this Session\'s files while cards show; a choice is a new card', async ({ page }) => {
  test.setTimeout(300_000);
  await openApp(page);
  const zone = addZone(page);
  await zone.locator('input[type=file]').setInputFiles(small);
  await expect.poll(() => cardNames(page, 'circular')).toEqual(['File 1: feature_location_search.gb']);
  const picker = page.locator('[data-setting=inputs] [data-circular-file-add] [data-session-file-picker]');
  await expect(picker.locator('option')).toHaveText(['Files in this Session', 'feature_location_search.gb']);
  const undoBefore = await undoCount(page);
  await picker.selectOption({ label: 'feature_location_search.gb' });
  await expect.poll(() => cardNames(page, 'circular')).toEqual([
    'File 1: feature_location_search.gb', 'File 2: feature_location_search.gb'
  ]);
  expect(await undoCount(page)).toBe(undoBefore + 1);
});

// D-16: a name that does not fit the folded header's file chip shortens at its start and keeps its end (the last
// characters of the stem and the extension) whole, so Files whose names differ only at their end stay apart; the
// header's accessible name and tooltip give the whole name. Both modes, through the one File card shell.
// D-17: the end follows the start's ellipsis with no gap (the start is as wide as the whole characters it keeps and
// the ellipsis), and where the header line would leave the names less than their room (`.file-card-fold-names`'s
// flex basis), the header's buttons go to a second line (OV-4588), clear of the chip.
const expectChipEnds = async (page, mode, names) => {
  const folded = cards(page, mode).locator(`[data-${mode}-source-fold]`);
  await expect(folded).toHaveCount(names.length, { timeout: 120_000 });
  for (const fold of await folded.all()) {
    if (await fold.evaluate((details) => details.open)) await fold.locator(':scope > summary').click();
  }
  await expect.poll(() => folded.evaluateAll((all) => all.filter((details) => details.open).length)).toBe(0);
  const chipsOf = () => cards(page, mode).evaluateAll((all) => {
    const chipGap = (start) => {
      const text = start.firstChild;
      const probe = Object.assign(document.createElement('span'), { textContent: '\u2026' });
      // The `font` shorthand reads as '' once a font-variant longhand such as tabular-nums is set, so copy the
      // longhands that set the ellipsis's width.
      const { fontFamily, fontSize, fontWeight, fontStyle, fontStretch, letterSpacing } = getComputedStyle(start);
      Object.assign(probe.style, {
        position: 'absolute', visibility: 'hidden', whiteSpace: 'pre', fontFamily, fontSize, fontWeight, fontStyle, fontStretch, letterSpacing
      });
      document.body.append(probe);
      const ellipsis = probe.getBoundingClientRect().width;
      probe.remove();
      const box = start.getBoundingClientRect().width;
      const range = document.createRange();
      range.setStart(text, 0);
      let kept = 0;
      let offset = 0;
      for (const char of text.data) {
        offset += char.length;
        range.setEnd(text, offset);
        const width = range.getBoundingClientRect().width;
        if (width + ellipsis > box + 1 / 64) break;
        kept = width;
      }
      return box - kept - ellipsis;
    };
    const overlaps = (a, b) => a.left < b.right - 0.5 && b.left < a.right - 0.5 && a.top < b.bottom - 0.5 && b.top < a.bottom - 0.5;
    return all.map((card) => {
      const chip = card.querySelector(':scope > details > summary .file-card-chip');
      const end = chip?.querySelector('[data-file-name-end]');
      const start = chip?.querySelector('[data-cut-text]');
      const names = card.querySelector(':scope > details > summary .file-card-fold-names');
      const actions = card.querySelector('.file-card-actions');
      const startCut = start && start.scrollWidth > start.clientWidth;
      return end && start && actions && {
        end: end.textContent,
        endWhole: end.scrollWidth <= end.clientWidth && end.getBoundingClientRect().right <= chip.getBoundingClientRect().right + 0.5,
        noGap: !startCut || chipGap(start) < 0.5,
        clearOfButtons: Array.from(actions.children).every((button) => !overlaps(chip.getBoundingClientRect(), button.getBoundingClientRect())),
        roomKept: names.getBoundingClientRect().width >= parseFloat(getComputedStyle(names).flexBasis) - 0.5,
        startCut,
        oneLine: card.querySelector(':scope > details > summary').getBoundingClientRect().height <= 40
      };
    });
  });
  const expected = (startCut, oneLine = true) => names.map((name) => ({
    end: name.slice(-8), endWhole: true, noGap: true, clearOfButtons: true, roomKept: true, startCut, oneLine
  }));
  // At the default viewport the three names do not fit: each shows its own end whole.
  await expect.poll(chipsOf, { message: `${mode}: each folded chip shows its name's end` }).toEqual(expected(true));
  const header = cards(page, mode).first().locator(':scope > details > summary');
  await expect(header).toHaveAttribute('aria-label', `File 1: ${names[0]}`);
  await header.focus();
  await expect(page.locator('.ui-tooltip')).toHaveText(names[0]);
  await header.blur();
  // A pane with room shows each name whole, as before.
  const paneWidth = await page.evaluate(() => window.__GBDRAW_APP__.sidebarWidth);
  await page.evaluate(() => { window.__GBDRAW_APP__.sidebarWidth = 600; });
  await expect.poll(chipsOf, { message: `${mode}: a wide pane shows the whole names` }).toEqual(expected(false));
  await expect(cards(page, mode).locator(`[data-${mode}-source-fold] > summary .file-card-chip`)).toHaveText(names);
  // The narrowest pane: the buttons go to a second line, so the chip keeps its room and shows its end (OV-4588).
  await page.evaluate(() => { window.__GBDRAW_APP__.sidebarWidth = 240; });
  // Whether a start is still cut there depends on the name; every other check holds for each.
  const narrow = async () => (await chipsOf()).map(({ startCut, ...rest }) => rest);
  await expect.poll(narrow, { message: `${mode}: a narrow pane puts the buttons on a second line` })
    .toEqual(expected(true, false).map(({ startCut, ...rest }) => rest));
  await page.evaluate((value) => { window.__GBDRAW_APP__.sidebarWidth = value; }, paneWidth);
  await expect.poll(chipsOf, { message: `${mode}: back at the default pane, one line again` }).toEqual(expected(true));
};

test('folded File headers keep the end of a long file name whole in both modes (D-16)', async ({ page }) => {
  test.setTimeout(300_000);
  await openApp(page);
  const names = BGC.map((file) => path.basename(file));
  await page.locator('[data-setting=inputs] [data-circular-file-add] input[type="file"]').setInputFiles(BGC);
  await expectChipEnds(page, 'circular', names);
  await showDrawing(page, { kind: 'linear' });
  await linearFileAdd(page).setInputFiles(BGC);
  await expectChipEnds(page, 'linear', names);
});

// Each Linear File card's header has Remove (PLAN section 3): a blank File among others goes at once, in one History
// step; the sole blank File 1 has none; any other File asks, Empty this slot first and focused, and the only File
// cannot be removed.
test('Linear File cards: the header Remove of a blank File removes it at once; any other File asks first', async ({ page }) => {
  test.setTimeout(300_000);
  await openLinear(page);
  const removeButtons = page.locator('[data-linear-record-list] [data-linear-source-remove]');
  // The sole blank File 1 is the empty list: no Remove.
  await expect(removeButtons).toHaveCount(0);
  await linearFileAdd(page).setInputFiles(BGC);
  await expect.poll(() => cardNames(page, 'linear')).toEqual([
    'File 1: BGC0000711.gbk', 'File 2: BGC0000708.gbk', 'File 3: BGC0000709.gbk'
  ]);
  // New Files that hold their input show folded (E17).
  await expect(page.locator('[data-linear-record-list] [data-linear-source-fold]:not([open])')).toHaveCount(3);
  await expect(removeButtons).toHaveCount(3);
  const dialog = page.locator('[data-linear-source-removal-dialog]');
  const removeFile = (n) => page.locator('[data-linear-record-list]').getByRole('button', { name: `Remove File ${n}`, exact: true });
  // A File with a file asks: Empty this slot is the primary choice and has the focus.
  await removeFile(2).click();
  await expect(dialog).toBeVisible();
  await expect(dialog.getByRole('button', { name: 'Empty this slot', exact: true })).toBeFocused();
  await expect(dialog.getByRole('button', { name: 'Remove file', exact: true })).toBeEnabled();
  let undoBefore = await undoCount(page);
  await dialog.getByRole('button', { name: 'Empty this slot', exact: true }).click();
  await expect(dialog).toHaveCount(0);
  await expect.poll(() => cardNames(page, 'linear')).toEqual([
    'File 1: BGC0000711.gbk', 'File 2: No file', 'File 3: BGC0000709.gbk'
  ]);
  expect(await undoCount(page)).toBe(undoBefore + 1);
  // The blank File 2 among others: its Remove deletes it at once, one History step, no dialog.
  undoBefore = await undoCount(page);
  await removeFile(2).click();
  await expect.poll(() => cardNames(page, 'linear')).toEqual(['File 1: BGC0000711.gbk', 'File 2: BGC0000709.gbk']);
  await expect(dialog).toHaveCount(0);
  expect(await undoCount(page)).toBe(undoBefore + 1);
  // Remove file through the dialog, down to one File.
  await removeFile(2).click();
  await dialog.getByRole('button', { name: 'Remove file', exact: true }).click();
  await expect.poll(() => cardNames(page, 'linear')).toEqual(['File 1: BGC0000711.gbk']);
  // The only File with a file still has Remove; its dialog offers Empty this slot and says why Remove file is off.
  await expect(removeButtons).toHaveCount(1);
  await removeFile(1).click();
  await expect(dialog.getByRole('button', { name: 'Empty this slot', exact: true })).toBeFocused();
  await expect(dialog.getByRole('button', { name: 'Remove file', exact: true })).toBeDisabled();
  await expect(dialog.getByText('The only File cannot be removed. Empty this slot to keep one input.', { exact: true })).toBeVisible();
  await dialog.getByRole('button', { name: 'Cancel', exact: true }).click();
  await expect(dialog).toHaveCount(0);
  await expect.poll(() => cardNames(page, 'linear')).toEqual(['File 1: BGC0000711.gbk']);
});

// Saves the Session, reloads the page and loads the saved Session.
const saveAndLoad = async (page, title) => {
  const download = page.waitForEvent('download');
  await evaluateWithRetainedPromise(page, async (sessionTitle) => {
    window.__GBDRAW_APP__.sessionTitle = sessionTitle;
    await window.__GBDRAW_APP__.saveSessionWithTitle();
  }, title);
  const saved = await (await download).path();
  await page.reload();
  await waitForAppShell(page);
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(saved);
  await page.waitForFunction(() => !window.__GBDRAW_APP__.sessionImportPending, null, { timeout: 180_000 });
};

// After a Session load, the Linear zone's "Files in this Session" offers the Session's files of its kind; a choice
// is a new File card of its own, also for a file a File already reads (D-07, D-10, OV-4587).
test('Linear Add files: a Session file chosen in the zone after a Load is a new File card of its own', async ({ page }) => {
  test.setTimeout(300_000);
  await openLinear(page);
  await linearFileAdd(page).setInputFiles(BGC.slice(1));
  await expect.poll(() => cardNames(page, 'linear')).toEqual(['File 1: BGC0000708.gbk', 'File 2: BGC0000709.gbk']);
  await saveAndLoad(page, 'linear-add-files');
  await showDrawing(page, { kind: 'linear' });
  await expect.poll(() => cardNames(page, 'linear')).toEqual(['File 1: BGC0000708.gbk', 'File 2: BGC0000709.gbk']);
  const picker = page.locator('[data-setting=inputs] [data-linear-file-add] [data-session-file-picker]');
  await expect(picker.locator('option')).toHaveText(['Files in this Session', 'BGC0000708.gbk', 'BGC0000709.gbk']);
  const undoBefore = await undoCount(page);
  await picker.selectOption({ label: 'BGC0000708.gbk' });
  const threeFiles = ['File 1: BGC0000708.gbk', 'File 2: BGC0000709.gbk', 'File 3: BGC0000708.gbk'];
  await expect.poll(() => cardNames(page, 'linear')).toEqual(threeFiles);
  expect(await undoCount(page)).toBe(undoBefore + 1);
  // The new File of a file a File already reads is its own File through a Save and Load too (OV-3703's file uid).
  await saveAndLoad(page, 'linear-add-files-3');
  await showDrawing(page, { kind: 'linear' });
  await expect.poll(() => cardNames(page, 'linear')).toEqual(threeFiles);
});
