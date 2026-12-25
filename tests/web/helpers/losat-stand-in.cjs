// The one LOSAT stand-in of the Playwright specs that draw LOSATP matches: a deterministic executor that returns a
// hit for every query and subject protein with the same sequence, so the raw and derived caches, the converter and the
// renderer run unchanged, and the Generate step that waits for a finished run and reads the drawn result.
const { expect } = require('@playwright/test');

/**
 * Install `window.__GBDRAW_LOSAT_EXECUTOR__`. `rowsByOutfmt` maps a job's outfmt to the value columns (after the query
 * and subject IDs) of each row of an identical protein pair; the `default` key serves every other outfmt. The page
 * records `__GBDRAW_LOSAT_EXECUTOR_CALLS__` (executor calls) and `__GBDRAW_LOSAT_EXECUTOR_OUTFMTS__` (the outfmt of each
 * job, in order).
 * @param {import('@playwright/test').Page} page
 * @param {{ rowsByOutfmt: Record<string, string[][]> }} stand
 */
const installLosatStandIn = (page, { rowsByOutfmt }) => page.addInitScript((rows) => {
  window.__GBDRAW_LOSAT_EXECUTOR_CALLS__ = 0;
  window.__GBDRAW_LOSAT_EXECUTOR_OUTFMTS__ = [];
  window.__GBDRAW_LOSAT_EXECUTOR__ = async (jobs, options) => {
    window.__GBDRAW_LOSAT_EXECUTOR_CALLS__ += 1;
    const proteins = (key) => [...String(options.sequences.get(key) || '')
      .matchAll(/^>(\S+)[^\n]*\n([^>]*)/gm)]
      .map((match) => [match[1], match[2].replace(/\s+/g, '')]);
    return jobs.map((job) => {
      window.__GBDRAW_LOSAT_EXECUTOR_OUTFMTS__.push(job.outfmt);
      const values = rows[job.outfmt] || rows.default;
      const subjects = proteins(job.subjectSequenceKey);
      const lines = proteins(job.querySequenceKey).flatMap(([queryId, querySequence]) => subjects
        .filter(([, subjectSequence]) => subjectSequence === querySequence)
        .flatMap(([subjectId]) => values.map((row) => [queryId, subjectId, ...row].join('\t'))));
      return { cacheKey: job.cacheKey, text: `${lines.join('\n')}\n` };
    });
  };
}, rowsByOutfmt);

/**
 * Click Generate Diagram, wait for one finished run without an error, then return what `collect` reads in the page.
 * @template T
 * @param {import('@playwright/test').Page} page @param {() => T} collect @returns {Promise<T>}
 */
const generateAndCollect = async (page, collect) => {
  const key = await page.evaluate(async () => (
    (await import('./js/state.js')).state.resultGenerationKey.value
  ));
  await page.getByRole('button', { name: 'Generate Diagram', exact: true }).click();
  await expect.poll(() => page.evaluate(async () => {
    const { state } = await import('./js/state.js');
    return {
      key: state.resultGenerationKey.value,
      processing: state.processing.value,
      error: state.errorLog.value?.summary || null
    };
  }), { timeout: 180000 }).toEqual({ key: key + 1, processing: false, error: null });
  return page.evaluate(collect);
};

module.exports = { installLosatStandIn, generateAndCollect };
