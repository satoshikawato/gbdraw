// OV-4086: a Result drawn on one circle keeps its region tables and comparison rings but draws none of them. One
// notice above the Result and one in each section name what it left out, read from Python's input summary; Run LOSAT
// is off, and Generate searches no ring.
const { test, expect } = require('@playwright/test');
const { generateAndWaitForResult, reveal, settleLive } = require('./helpers/app-lifecycle.cjs');
const { load } = require('./helpers/mode-transition.cjs');

const SAKAI_RINGS = 'gbdraw/web/gallery/sessions/ecoli_o157_sakai_rings.gbdraw';
const SHOTS = process.env.GBDRAW_ONE_CIRCLE_SHOTS || '';

test('one circle names the region tables and rings it leaves out, above the Result and in each section (OV-4086)', async ({ browser }) => {
  test.setTimeout(600_000);
  const page = await load(browser, SAKAI_RINGS);
  try {
    await settleLive(page);
    await expect(page.getByTestId('one-circle-omitted-notice')).toHaveCount(0);
    await (await reveal(page.locator('input[type="checkbox"][data-circular-one-circle-setting]'))).check({ timeout: 60_000 });
    // The draft refuses a new ring at once; the shown Result still draws its rings.
    await expect(page.locator('p[data-one-circle-add-off="conservation"]')).toHaveCount(1);
    await expect(page.locator('input[type="radio"][value="losat"]')).toBeDisabled();
    expect(await page.evaluate(() => window.__GBDRAW_APP__.circularConservation.source), 'the rings keep their LOSAT source')
      .toBe('losat');
    await generateAndWaitForResult(page);
    await settleLive(page);
    const notice = page.getByTestId('one-circle-omitted-notice');
    await expect(notice).toHaveCount(1);
    await expect(notice).toContainText(/region/i);
    await expect(notice).toContainText(/comparison/i);
    for (const kind of ['regions', 'conservation']) {
      await expect(page.locator(`p[data-one-circle-omitted="${kind}"]`), `the ${kind} section names its inputs`).toHaveCount(1);
    }
    await expect(page.locator('p[data-one-circle-omitted="depth"]'), 'no depth table, no depth notice').toHaveCount(0);
    // Generate searched no ring: the Result's input summary names each ring by its comparison sequences.
    const omitted = await page.evaluate(async () => {
      const { state } = await import('./js/state.js');
      return state.inputSummaries.value.flatMap((summary) => summary.oneCircleOmitted || [])
        .map((entry) => entry.kind);
    });
    expect(omitted.filter((kind) => kind === 'conservation')).toHaveLength(3);
    if (SHOTS) {
      await notice.screenshot({ path: `${SHOTS}/result-notice.png` });
      for (const kind of ['regions', 'conservation']) {
        const section = page.locator(`p[data-one-circle-omitted="${kind}"]`);
        await reveal(section);
        await section.scrollIntoViewIfNeeded();
        await section.locator('xpath=..').screenshot({ path: `${SHOTS}/section-${kind}.png` });
      }
      await page.screenshot({ path: `${SHOTS}/page.png` });
    }
  } finally {
    await page.context().close();
  }
});

test('one circle names the depth tables it leaves out, above the Result and in Depth TSV tracks (OV-4086)', async ({ browser }) => {
  test.setTimeout(600_000);
  const page = await load(browser, 'gbdraw/web/gallery/sessions/hepatoplasma_scabrum_depth.gbdraw');
  try {
    await settleLive(page);
    await (await reveal(page.locator('input[type="checkbox"][data-circular-one-circle-setting]'))).check({ timeout: 60_000 });
    await generateAndWaitForResult(page);
    await settleLive(page);
    await expect(page.getByTestId('one-circle-omitted-notice')).toContainText(/depth/i);
    const section = page.locator('p[data-one-circle-omitted="depth"]');
    await expect(section).toHaveCount(1);
    if (SHOTS) {
      await reveal(section);
      await section.scrollIntoViewIfNeeded();
      await section.locator('xpath=..').screenshot({ path: `${SHOTS}/section-depth.png` });
      await page.getByTestId('one-circle-omitted-notice').screenshot({ path: `${SHOTS}/result-notice-depth.png` });
    }
  } finally {
    await page.context().close();
  }
});
