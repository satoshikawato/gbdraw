const { test, expect } = require('@playwright/test');
const { evaluateWithRetainedPromise, expectSessionLoadedWithoutWarnings, openApp } = require('./helpers/app-lifecycle.cjs');
const { showDrawing } = require('./helpers/drawing-bar.cjs');

// Issue #2166: LOSATP Pairwise matches draw each protein match over both whole CDSs ("Whole CDS", cds) or over the
// codons each aligned region (HSP) aligns ("Aligned regions (HSP)", hsp). The control shows only for Pairwise matches,
// a change is one History step, and Save then Load keeps it with the stored hsp search.

// Two 15-residue proteins; each CDS holds its protein codon for codon and a stop codon (48 bases), so its HSPs map
// onto its codons. The CDSs of PairB sit 3 bases further than those of PairA.
const PROTEINS = { a: 'MKFGPKFGPKFGPKF', b: 'MAEGLRDTSVNQHYC' };
const CDS_STARTS = { PairA: [1, 61], PairB: [4, 64] };

const makeGenbank = (recordId) => {
  const origin = 'atg'.repeat(40).match(/.{1,60}/g).map((chunk, index) => (
    `${String(index * 60 + 1).padStart(9)} ${chunk.match(/.{1,10}/g).join(' ')}`
  )).join('\n');
  const cds = Object.keys(PROTEINS).map((suffix, index) => {
    const start = CDS_STARTS[recordId][index];
    return `     CDS             ${start}..${start + 47}
                     /locus_tag="${recordId}_${suffix}"
                     /protein_id="${recordId}_${suffix}"
                     /translation="${PROTEINS[suffix]}"`;
  }).join('\n');
  return `LOCUS       ${recordId.padEnd(24)} 120 bp    DNA     linear   UNA 01-JAN-2000
DEFINITION  LOSATP match extent browser test.
ACCESSION   ${recordId}
VERSION     ${recordId}
KEYWORDS    .
SOURCE      synthetic construct
  ORGANISM  synthetic construct
            .
FEATURES             Location/Qualifiers
${cds}
ORIGIN
${origin}
//
`;
};

const SOURCES = ['PairA', 'PairB'].map((recordId) => ({
  name: `${recordId}.gbk`, content: makeGenbank(recordId)
}));

// The LOSATP output of each pair of identical proteins. A Whole CDS search (outfmt 6, one HSP per subject) gets one
// row; an hsp search (outfmt "6 std btop") gets both HSPs, residues 1-8 and 10-15, each with its own values and a BTOP
// that agrees with its coordinates; every row passes the Linear default filters (bitscore 50, E-value 0.01). The
// converter, the band mapper and the renderer run unchanged.
const WHOLE_CDS_ROW = ['100.000', '15', '0', '0', '1', '15', '1', '15', '1e-30', '80.0'];
const HSP_ROWS = [
  ['100.000', '8', '0', '0', '1', '8', '1', '8', '1e-20', '60.0', '8'],
  ['100.000', '6', '0', '0', '10', '15', '10', '15', '2e-10', '55.5', '6']
];

const installProteinExecutor = (page) => page.addInitScript(({ wholeCdsRow, hspRows }) => {
  window.__GBDRAW_MATCH_EXTENT_EXECUTOR__ = [];
  window.__GBDRAW_LOSAT_EXECUTOR__ = async (jobs, options) => {
    const proteins = (key) => [...String(options.sequences.get(key) || '')
      .matchAll(/^>(\S+)[^\n]*\n([^>]*)/gm)]
      .map((match) => [match[1], match[2].replace(/\s+/g, '')]);
    return jobs.map((job) => {
      window.__GBDRAW_MATCH_EXTENT_EXECUTOR__.push(job.outfmt);
      const values = job.outfmt === '6 std btop' ? hspRows : [wholeCdsRow];
      const subjects = proteins(job.subjectSequenceKey);
      const rows = proteins(job.querySequenceKey).flatMap(([queryId, querySequence]) => subjects
        .filter(([, subjectSequence]) => subjectSequence === querySequence)
        .flatMap(([subjectId]) => values.map((row) => [queryId, subjectId, ...row].join('\t'))));
      return { cacheKey: job.cacheKey, text: `${rows.join('\n')}\n` };
    });
  };
}, { wholeCdsRow: WHOLE_CDS_ROW, hspRows: HSP_ROWS });

const matchExtent = (page) => page.getByRole('combobox', { name: 'LOSATP match extent', exact: true });
const losatpMode = (page) => page.getByRole('combobox', { name: 'LOSATP mode', exact: true });

// Two GenBank files, all-adjacent LOSATP in the given mode.
const openPair = async (page, mode) => {
  await installProteinExecutor(page);
  await openApp(page);
  await showDrawing(page, { kind: 'linear' });
  for (const [index, source] of SOURCES.entries()) {
    if (index > 0) await page.getByRole('button', { name: 'Add sequence' }).first().click();
    const chooser = page.waitForEvent('filechooser');
    await page.getByRole('button', { name: 'Choose GenBank / DDBJ File' }).nth(index).click();
    await (await chooser).setFiles({ name: source.name, mimeType: 'text/plain', buffer: Buffer.from(source.content) });
  }
  await expect.poll(() => page.evaluate(() => (
    window.__GBDRAW_APP__.linearSeqs.map((sequence) => sequence.gb?.name || '')
  ))).toEqual(SOURCES.map((source) => source.name));
  await page.getByRole('button', { name: 'Run LOSAT for all adjacent pairs' }).click();
  await page.getByRole('group', { name: 'LOSAT Mode' }).getByRole('button', { name: 'LOSATP', exact: true }).click();
  await losatpMode(page).selectOption(mode);
};

const storedExtent = (page) => page.evaluate(() => window.__GBDRAW_APP__.losat.blastp.matchExtent);

// Generate, then each drawn match: its query and subject spans and the values of the alignment it draws.
const generate = async (page) => {
  const key = await page.evaluate(async () => (await import('./js/state.js')).state.resultGenerationKey.value);
  await page.getByRole('button', { name: 'Generate Diagram', exact: true }).click();
  await expect.poll(() => page.evaluate(async () => {
    const { state } = await import('./js/state.js');
    return {
      key: state.resultGenerationKey.value,
      processing: state.processing.value,
      error: state.errorLog.value?.summary || null
    };
  }), { timeout: 180000 }).toEqual({ key: key + 1, processing: false, error: null });
  return page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const svg = new DOMParser().parseFromString(app.currentResults()[app.selectedResultIndex].content, 'image/svg+xml');
    const value = (node, name) => node.getAttribute(name) || '';
    return {
      matches: [...svg.querySelectorAll('[data-pairwise-match-style]')].map((node) => ({
        // Protein IDs are per-page runtime handles, so matches compare by coordinates.
        span: `${value(node, 'data-qstart')}-${value(node, 'data-qend')} ${value(node, 'data-sstart')}-${value(node, 'data-send')}`,
        width: Number(value(node, 'data-qend')) - Number(value(node, 'data-qstart')) + 1,
        length: value(node, 'data-alignment-length')
      })).sort((left, right) => left.span.localeCompare(right.span, 'en', { numeric: true })),
      searches: [...window.__GBDRAW_MATCH_EXTENT_EXECUTOR__]
    };
  });
};

test('Match extent shows only for LOSATP Pairwise matches, and a change of it is one History step', async ({ page }) => {
  test.setTimeout(180000);
  await openPair(page, 'pairwise');
  await expect(matchExtent(page)).toBeVisible();
  await expect(matchExtent(page)).toHaveValue('cds');
  await expect(matchExtent(page).locator('option')).toHaveText(['Whole CDS', 'Aligned regions (HSP)']);
  for (const mode of ['orthogroup', 'collinear']) {
    await losatpMode(page).selectOption(mode);
    await expect(matchExtent(page)).toHaveCount(0);
  }
  await losatpMode(page).selectOption('pairwise');
  await expect(matchExtent(page)).toHaveValue('cds');

  const undoCount = () => page.evaluate(() => window.__GBDRAW_HISTORY__.getUndoCount());
  const before = await undoCount();
  await matchExtent(page).selectOption('hsp');
  await expect.poll(undoCount).toBe(before + 1);
  expect(await storedExtent(page)).toBe('hsp');
  await page.getByRole('button', { name: 'Undo', exact: true }).first().click();
  await expect(matchExtent(page)).toHaveValue('cds');
  expect(await storedExtent(page)).toBe('cds');
  expect(await undoCount()).toBe(before);
});

test('Aligned regions (HSP) draws each HSP over its codons, shows its values, and Save then Load keeps it', async ({ page, browser }, testInfo) => {
  test.setTimeout(480000);
  await openPair(page, 'pairwise');
  const wholeCds = await generate(page);
  // One match per protein pair, over both whole CDSs (the stop codon included).
  expect(wholeCds.matches.map(({ span }) => span)).toEqual(['1-48 4-51', '61-108 64-111']);
  expect(wholeCds.searches).toEqual(['6']);

  await matchExtent(page).selectOption('hsp');
  const hsp = await generate(page);
  expect(hsp.searches).toEqual(['6', '6 std btop']);
  // Each pair's two HSPs: residues 1-8 on codons 1-8, and residues 10-15 on codons 10-15 and the stop codon after the
  // protein's last residue; the unaligned codon 9 is in no match.
  expect(hsp.matches).toEqual([
    { span: '1-24 4-27', width: 24, length: '8' },
    { span: '28-48 31-51', width: 21, length: '6' },
    { span: '61-84 64-87', width: 24, length: '8' },
    { span: '88-108 91-111', width: 21, length: '6' }
  ]);
  expect(hsp.matches.length).toBeGreaterThan(wholeCds.matches.length);
  expect(Math.max(...hsp.matches.map(({ width }) => width)))
    .toBeLessThan(Math.min(...wholeCds.matches.map(({ width }) => width)));

  // The popup of the second HSP of protein b shows the values of that HSP's row.
  const band = page.locator('.shadow-xl.origin-top > svg [data-gbdraw-match-id][data-qstart="88"][data-qend="108"]');
  await expect(band).toHaveCount(1);
  await band.focus();
  await band.press('Enter');
  const popup = page.getByRole('dialog', { name: 'Pairwise match details' });
  await expect(popup).toBeVisible();
  const shown = Object.fromEntries(await popup.locator('.pairwise-match-popup-row').evaluateAll((rows) => rows.map((row) => [
    row.querySelector('.pairwise-match-popup-key').textContent.trim(),
    row.querySelector('.pairwise-match-popup-value').textContent.trim()
  ])));
  const [identity, length, , , , , , , evalue, bitscore] = HSP_ROWS[1];
  expect({
    identity: Number(shown.Identity),
    length: Number(shown['Alignment length']),
    evalue: Number(shown['E-value']),
    bitscore: Number(shown.Bitscore)
  }).toEqual({ identity: Number(identity), length: Number(length), evalue: Number(evalue), bitscore: Number(bitscore) });
  await popup.getByRole('button', { name: 'Close match popup' }).click();

  const saved = testInfo.outputPath('losatp-hsp.gbdraw');
  const download = page.waitForEvent('download', { timeout: 120000 });
  const outcome = await evaluateWithRetainedPromise(page, async () => {
    window.__GBDRAW_APP__.sessionTitle = 'losatp-hsp';
    return (await window.__GBDRAW_APP__.saveSessionWithTitle())?.status;
  });
  expect(outcome).toBe('saved');
  await (await download).saveAs(saved);

  const context = await browser.newContext();
  try {
    const loaded = await context.newPage();
    await installProteinExecutor(loaded);
    await openApp(loaded);
    await loaded.locator('input[accept*=".gbdraw"]').first().setInputFiles(saved);
    await expectSessionLoadedWithoutWarnings(loaded);
    await expect(matchExtent(loaded)).toHaveValue('hsp', { timeout: 60000 });
    expect(await storedExtent(loaded)).toBe('hsp');
    // The stored hsp search draws the same matches, with no LOSAT run.
    const replayed = await generate(loaded);
    expect(replayed.searches).toEqual([]);
    expect(replayed.matches).toEqual(hsp.matches);
  } finally {
    await context.close();
  }
});
