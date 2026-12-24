// Circular comparison rings through History, a running Generate, and the ring order of the custom track stack.
// - OV-2445: Undo past a Track stack edit made before a Generate that searched the rings, then Generate: the
//   Generate's adoption of its ring result (the series keys, the managed stack rows, the ring files) is part of its
//   History step, so Undo, Redo, a second Undo, and a Save and Load after the Undo keep the stack rows on their rings.
// - OV-2317: while a Generate runs, the source radio's and Add comparison sequence's handlers refuse with the run's
//   busy answer, as their disabled controls show, and change no ring.
// - OV-3852 (Owner's choice A, 2026-11-18): with Use custom stack on, Move series and a move of a ring's Track stack
//   row change one ring order: the list, the stack rows and the drawn rings agree, and each move is one Undo step.
// - OV-4032: a ring label field keeps its focus and its ring across the commit of a Generate, the rings' first or a
//   later one, also after Move series.
const { test, expect } = require('@playwright/test');
const path = require('node:path');
const { evaluateWithRetainedPromise, reveal } = require('./helpers/app-lifecycle.cjs');
const { load, download } = require('./helpers/mode-transition.cjs');
const { settleLive } = require('./helpers/live-generate-parity.cjs');

const root = path.resolve(process.env.GBDRAW_REPO || process.cwd());
const HMMT = path.join(root, 'gbdraw/web/gallery/sessions/HmmtDNA_basic_circular.gbdraw');
// Each case runs two or three Generates with their searches.
test.describe.configure({ timeout: 240000 });

// Add comparison sequence through its real file input.
const addRing = async (page, name) => {
  await reveal(page.getByRole('button', { name: 'Add comparison sequence', exact: true }));
  const input = page.locator('input[type=file][accept*=".fasta"][data-history-managed]').last();
  await input.setInputFiles({ name: `${name}.fasta`, mimeType: 'text/plain', buffer: Buffer.from(`>${name}\nACGTACGTACGTACGTACGTACGT\n`) });
  await page.evaluate(() => window.__GBDRAW_APP__.settleComparisonRecordLabels?.());
};
// A stub LOSAT search: each job gives one hit, so each ring draws.
const stubLosat = (page) => page.evaluate(async () => {
  const { state } = await import('./js/state.js');
  state.losatExecution.executionMode = 'serial';
  window.__GBDRAW_LOSAT_EXECUTOR__ = async (jobs) => jobs.map((job, index) => ({
    cacheKey: job.cacheKey,
    text: `${job.queryName || 'query'}\tNC_012920.1\t99\t${2100 + index}\t3\t0\t1\t${2100 + index}\t1\t${2100 + index}\t1e-20\t500\n`
  }));
});
/** HmmtDNA with rings a, b, c added by Add comparison sequence and Use custom stack on. */
const loadRings = async (browser) => {
  const page = await load(browser, HMMT);
  await stubLosat(page);
  for (const name of ['ringa', 'ringb', 'ringc']) await addRing(page, name);
  await page.evaluate(() => window.__GBDRAW_APP__.setCircularTrackSlotsEnabled(true));
  // The stack's step ends here, so Undo back to the start leaves the stack on.
  await page.evaluate(() => window.__GBDRAW_HISTORY__.settlePendingIntent());
  return page;
};
const generate = async (page) => {
  const key = await page.evaluate(async () => (await import('./js/state.js')).state.resultGenerationKey.value);
  await page.getByRole('button', { name: 'Generate Diagram', exact: true }).click();
  await page.waitForFunction(() => !window.__GBDRAW_APP__.processing, null, { timeout: 180000 });
  await settleLive(page);
  return page.evaluate(async (before) => {
    const { state } = await import('./js/state.js');
    return { generated: state.resultGenerationKey.value > before, error: state.errorLog.value?.code ?? null };
  }, key);
};
// The rings as the list, the stack rows and the drawn figure show them, and whether each ring row names a series.
const rings = (page) => page.evaluate(async () => {
  const { state } = await import('./js/state.js');
  const app = window.__GBDRAW_APP__;
  const drawing = state.activeDrawing();
  const series = drawing.circularConservation.series.map((entry) => ({ label: String(entry.label || ''), key: String(entry.sourceKey || '') }));
  const rows = drawing.adv.circular_track_slots.filter((slot) => slot.renderer === 'sequence_conservation')
    .map((slot) => ({ id: slot.id, key: String(slot.params.series_key || ''), width: slot.width ?? null }));
  const result = app.currentResults()[app.selectedResultIndex];
  const svg = result ? new DOMParser().parseFromString(String(result.content), 'image/svg+xml') : null;
  // Each drawn ring, outermost first, by the series place it draws.
  const groups = svg ? [...svg.querySelectorAll('[data-gbdraw-slot-renderer="sequence_conservation"]')] : [];
  const drawn = groups.map((group) => Number(group.getAttribute('data-source-index')));
  // Each drawn ring's stack row, in the order the figure draws them (its group id ends with the row id).
  const drawnRows = groups.map((group) => String(group.id).replace(/^track_slot_[0-9a-f]+_/, ''));
  const keys = new Set(series.map((entry) => entry.key));
  return { series, rows, drawn, drawnRows, rowsOnSeries: rows.every((row) => keys.has(row.key)) };
});
const undoCount = (page) => page.evaluate(() => window.__GBDRAW_HISTORY__.getUndoCount());
const clickHistory = async (page, name) => {
  await page.getByRole('button', { name }).first().click();
  await page.waitForFunction(() => !window.__GBDRAW_APP__.processing);
  await settleLive(page);
};
// A Track stack edit before any search: ring a's row 30 px wide (one History step).
const widenRingA = (page) => evaluateWithRetainedPromise(page, async () => {
  const { state } = await import('./js/state.js');
  await window.__GBDRAW_HISTORY__.runUndoable('Width', () => {
    state.activeDrawing().adv.circular_track_slots.find((slot) => slot.id === 'conservation_ringa').width = '30px';
  });
});

test.describe('OV-2445: Undo across a Generate that searched the rings', () => {
  for (const after of ['generate', 'redo', 'undo again', 'save and load']) {
    test(`Undo past a stack edit, then ${after}: the rows stay on their rings and Generate draws`, async ({ browser }, testInfo) => {
      let page = await loadRings(browser);
      const start = await undoCount(page);
      await widenRingA(page);
      expect(await generate(page)).toEqual({ generated: true, error: null });
      expect((await rings(page)).rowsOnSeries).toBe(true);
      while ((await undoCount(page)) > start) await clickHistory(page, /^Undo/);
      const undone = await rings(page);
      expect(undone.rowsOnSeries, JSON.stringify(undone)).toBe(true);
      expect(undone.rows.map((row) => row.width)).toEqual([null, null, null]);
      if (after === 'redo') {
        await clickHistory(page, /^Redo/);
        expect((await rings(page)).rows.map((row) => row.width)).toEqual(['30px', null, null]);
      }
      if (after === 'undo again') {
        await clickHistory(page, /^Redo/);
        await clickHistory(page, /^Undo/);
      }
      if (after === 'save and load') {
        const file = testInfo.outputPath('undone.gbdraw');
        await download(page, 'Save Session', file);
        await page.context().close();
        page = await load(browser, file);
        await stubLosat(page);
      }
      const state = await rings(page);
      expect(state.rowsOnSeries, JSON.stringify(state)).toBe(true);
      expect(await generate(page)).toEqual({ generated: true, error: null });
      const drawn = await rings(page);
      expect(drawn.rowsOnSeries, JSON.stringify(drawn)).toBe(true);
      expect(drawn.drawn).toHaveLength(3);
      await page.context().close();
    });
  }
});

// Hold the next Generate in its LOSAT search until `window.__RELEASE_SEARCH__()`. OV-4033: a Generate after a
// Generate of the same rings reads their searches from the LOSAT cache and calls no search, so the cache is emptied,
// and the resolver of an earlier Generate is dropped: `startHeldGenerate` then returns only once this Generate holds
// in its search, inside its History step. Without both it returned while the run went on unheld, and keys typed then
// could straddle the begin of the Generate's step, which commits the open edit as a step of its own (R11).
const holdSearch = (page) => page.evaluate(async () => {
  (await import('./js/state.js')).state.losatCache.value.clear();
  window.__RELEASE_SEARCH__ = null;
  const search = window.__GBDRAW_LOSAT_EXECUTOR__;
  window.__GBDRAW_LOSAT_EXECUTOR__ = async (jobs) => {
    await new Promise((resolve) => { window.__RELEASE_SEARCH__ = resolve; });
    window.__GBDRAW_LOSAT_EXECUTOR__ = search;
    return search(jobs);
  };
});
const startHeldGenerate = async (page) => {
  await page.evaluate(() => { window.__RUN__ = Promise.resolve(window.__GBDRAW_APP__.runAnalysis()).catch(() => null); });
  await page.waitForFunction(() => window.__RELEASE_SEARCH__ && window.__GBDRAW_APP__.processing, null, { timeout: 120000 });
};
const finishHeldGenerate = async (page) => {
  await page.evaluate(() => window.__RELEASE_SEARCH__());
  await page.evaluate(() => window.__RUN__);
  await page.waitForFunction(() => !window.__GBDRAW_APP__.processing, null, { timeout: 120000 });
  await settleLive(page);
};
// What the edits below change: the order of the stack's other rows, Track type, Separate Strands, a Wrap Rows
// setting of the same drawing, and ring a's colour, ring b's label and the ring width, which the Generate's adoption
// of its rings keeps as the user left them (OV-3957; the width is read by the request after the searches, so here it
// guards only the History steps, and the node case of OV-3959 edits it after the request is built).
const layoutEdits = (page) => page.evaluate(async () => {
  const { state } = await import('./js/state.js');
  const drawing = state.activeDrawing();
  const [ringA, ringB] = drawing.circularConservation.series;
  return {
    otherRows: drawing.adv.circular_track_slots.filter((slot) => slot.renderer !== 'sequence_conservation').map((slot) => slot.id),
    trackType: drawing.form.track_type,
    strands: drawing.form.separate_strands,
    normalize: drawing.form.normalize_length,
    ringAColor: ringA.color ?? null,
    ringBLabel: ringB.label,
    ringWidth: drawing.circularConservation.ring_width ?? null
  };
});
// One History step of each edit kind whose control stays enabled while a Generate runs.
const LAYOUT_EDITS = ['a move of a stack row that is no ring', 'Track type', 'Separate Strands', 'Wrap Rows',
  'Ring a colour', 'Ring b label', 'Ring width'];
/** Makes each edit as its own History step; returns the edited values after each. */
const editLayout = async (page) => {
  const states = [];
  for (const edit of LAYOUT_EDITS) {
    await evaluateWithRetainedPromise(page, async (which) => {
      const { state } = await import('./js/state.js');
      const app = window.__GBDRAW_APP__;
      const drawing = state.activeDrawing();
      await window.__GBDRAW_HISTORY__.runUndoable(which, () => {
        if (which === 'a move of a stack row that is no ring') {
          const slots = drawing.adv.circular_track_slots;
          const ring = (slot) => slot.renderer === 'sequence_conservation';
          const at = slots.findIndex((slot, index) => !ring(slot) && slots[index + 1] && !ring(slots[index + 1])
            && app.canMoveCircularTrackSlot(index, 1));
          if (at < 0) throw new Error('no movable row');
          app.moveCircularTrackSlot(at, at + 1);
        } else if (which === 'Track type') {
          drawing.form.track_type = drawing.form.track_type === 'middle' ? 'tuckin' : 'middle';
        } else if (which === 'Separate Strands') {
          drawing.form.separate_strands = !drawing.form.separate_strands;
        } else if (which === 'Wrap Rows') {
          drawing.form.normalize_length = !drawing.form.normalize_length;
        } else if (which === 'Ring a colour') {
          drawing.circularConservation.series[0].color = '#a1b2c3';
        } else if (which === 'Ring b label') {
          drawing.circularConservation.series[1].label = 'ring b edited while searching';
        } else {
          drawing.circularConservation.ring_width = 12;
        }
      });
      await window.__GBDRAW_HISTORY__.settlePendingIntent();
    }, edit);
    states.push(await layoutEdits(page));
  }
  return states;
};

// HIGH 1 of the review of 19062f0c6: the Generate's History step holds the rings as its adoption found and left them,
// so an edit made while it searched stays through the Undo of the Generate and through a failed Generate's rollback,
// and its own Undo step undoes it.
test.describe('OV-2445: edits made while a Generate searches', () => {
  for (const outcome of ['committed', 'failed']) {
    test(`stay through the ${outcome === 'committed' ? 'Undo of the Generate' : 'rollback of a failed Generate'}, and each Undo undoes one`, async ({ browser }) => {
      const page = await loadRings(browser);
      const start = await undoCount(page);
      const original = await layoutEdits(page);
      await holdSearch(page);
      if (outcome === 'failed') {
        // History's finalization of the Generate throws after its adoption: the Generate rolls back.
        await page.evaluate(() => {
          window.__GBDRAW_TEST_HOOKS__ = { onSessionLifecycleEvent: ({ name }) => {
            if (name === 'history.finalization-started') throw new Error('finalization refused by the test');
          } };
        });
      }
      await startHeldGenerate(page);
      const states = [original, ...await editLayout(page)];
      const edited = states[LAYOUT_EDITS.length];
      expect(edited.otherRows).not.toEqual(original.otherRows);
      await finishHeldGenerate(page);
      await page.evaluate(() => { delete window.__GBDRAW_TEST_HOOKS__; });
      expect(await layoutEdits(page), 'after the Generate').toEqual(edited);
      expect((await rings(page)).rowsOnSeries).toBe(true);
      if (outcome === 'committed') {
        expect(await undoCount(page)).toBe(start + LAYOUT_EDITS.length + 1);
        await clickHistory(page, /^Undo/);
        expect(await layoutEdits(page), 'the Undo of the Generate').toEqual(edited);
        expect((await rings(page)).rowsOnSeries).toBe(true);
      } else {
        expect(await undoCount(page)).toBe(start + LAYOUT_EDITS.length);
      }
      for (let undone = 1; undone <= LAYOUT_EDITS.length; undone += 1) {
        await clickHistory(page, /^Undo/);
        expect(await layoutEdits(page), `the Undo of ${LAYOUT_EDITS[LAYOUT_EDITS.length - undone]}`)
          .toEqual(states[LAYOUT_EDITS.length - undone]);
      }
      expect((await rings(page)).rowsOnSeries).toBe(true);
      await page.context().close();
    });
  }
});

// Review r2 of 688f9e1a8, MEDIUM 2: a ring label typed while a Generate searches, in a field that keeps the focus until
// after the Generate commits, is one History step that opened before the adoption and closes after it. The Generate's
// step gives back only what its adoption changed, so after the Undo of both the label is the one before the Generate.
test.describe('a ring label typed across the commit of a Generate', () => {
  // The rings' first Generate names each ring by its searched table; a later one replays those tables. The ring list
  // keeps its rows (and the field its focus) through either commit, as each row stays its ring's (OV-4032).
  for (const which of ['first', 'later']) {
    test(`has its own Undo step, and the Undo of both gives back the label it had (the ${which} Generate)`, async ({ browser }) => {
      const page = await loadRings(browser);
      const label = () => page.evaluate(async () => (await import('./js/state.js')).state.activeDrawing().circularConservation.series[1].label);
      if (which === 'later') {
        await holdSearch(page);
        await startHeldGenerate(page);
        await finishHeldGenerate(page);
      }
      const original = await label();
      const start = await undoCount(page);
      await holdSearch(page);
      await startHeldGenerate(page);
      const input = page.getByLabel('Comparison ring label 2', { exact: true });
      await reveal(input);
      // The run's processing overlay takes the pointer; the field is reached from the keyboard.
      await input.focus();
      await input.pressSequentially(' typed');
      await finishHeldGenerate(page);
      await expect(input).toBeFocused();
      await input.press('Tab');
      await page.evaluate(() => window.__GBDRAW_HISTORY__.settlePendingIntent());
      expect(await label()).toBe(`${original} typed`);
      expect((await rings(page)).rowsOnSeries).toBe(true);
      const steps = await page.evaluate(() => window.__GBDRAW_HISTORY__.timeline().undo.map((step) => [step.sequence, step.label, step.detail]));
      expect(await undoCount(page), JSON.stringify(steps)).toBe(start + 2);
      await clickHistory(page, /^Undo/);
      await clickHistory(page, /^Undo/);
      expect(await label(), 'the Undo of the label and of the Generate').toBe(original);
      expect((await rings(page)).rowsOnSeries).toBe(true);
      await clickHistory(page, /^Redo/);
      await clickHistory(page, /^Redo/);
      expect(await label(), 'the Redo of both').toBe(`${original} typed`);
      expect((await rings(page)).rowsOnSeries).toBe(true);
      await page.context().close();
    });
  }
});

// OV-4032, review r1: Move series changes the rings' order but not their rows. A Generate after it, the rings' first or
// a later one, keeps each ring in its own row: the label field focused during the search stays the moved ring's, and
// the text typed before and after the commit goes to that ring (Use custom stack off, as a new drawing has it).
test.describe('OV-4032: a ring label field after Move series', () => {
  for (const which of ['first', 'later']) {
    test(`stays its ring's across the commit of the ${which} Generate`, async ({ browser }) => {
      const page = await load(browser, HMMT);
      await stubLosat(page);
      for (const name of ['ringa', 'ringb']) await addRing(page, name);
      const labels = () => page.evaluate(async () => (await import('./js/state.js')).state.activeDrawing().circularConservation.series
        .map((entry) => String(entry.label || '')));
      if (which === 'later') expect(await generate(page)).toEqual({ generated: true, error: null });
      const [a, b] = await labels();
      await click(page, 'Move series inward');
      expect(await labels()).toEqual([b, a]);
      await holdSearch(page);
      await startHeldGenerate(page);
      const input = page.getByLabel('Comparison ring label 1', { exact: true });
      await reveal(input);
      await input.focus();
      await input.pressSequentially(' x');
      await finishHeldGenerate(page);
      await expect(input).toBeFocused();
      await expect(input).toHaveValue(`${b} x`);
      await input.pressSequentially('yz');
      await input.press('Tab');
      await page.evaluate(() => window.__GBDRAW_HISTORY__.settlePendingIntent());
      expect(await labels()).toEqual([`${b} xyz`, a]);
      await page.context().close();
    });
  }
});

test.describe('OV-2317: ring handlers during a running Generate', () => {
  for (const kind of ['source radio', 'Add comparison sequence']) {
    test(`the ${kind} handler refuses while a Generate runs, and the Generate draws its rings`, async ({ browser }) => {
      const page = await loadRings(browser);
      // Hold the Generate in its LOSAT search.
      await page.evaluate(() => {
        const search = window.__GBDRAW_LOSAT_EXECUTOR__;
        window.__GBDRAW_LOSAT_EXECUTOR__ = async (jobs) => {
          await new Promise((resolve) => { window.__RELEASE_SEARCH__ = resolve; });
          return search(jobs);
        };
      });
      const before = await rings(page);
      await page.evaluate(() => { window.__RUN__ = window.__GBDRAW_APP__.runAnalysis(); });
      await page.waitForFunction(() => window.__RELEASE_SEARCH__ && window.__GBDRAW_APP__.processing, null, { timeout: 120000 });
      const answer = await page.evaluate(async (which) => {
        const app = window.__GBDRAW_APP__;
        const file = new File(['>q\nACGTACGTACGTACGTACGTACGT\n'], 'ringq.fasta', { type: 'text/plain' });
        const result = which === 'source radio'
          ? await app.changeCircularConservationSource('upload')
          : await app.addCircularConservationComparisonFile({ target: { files: [file], value: '' } });
        return result ?? null;
      }, kind);
      expect(answer?.status).toBe('busy');
      expect(await rings(page)).toEqual(before);
      await page.evaluate(() => window.__RELEASE_SEARCH__());
      await page.evaluate(() => window.__RUN__);
      await page.waitForFunction(() => !window.__GBDRAW_APP__.processing, null, { timeout: 120000 });
      await settleLive(page);
      const after = await rings(page);
      expect(await page.evaluate(async () => (await import('./js/state.js')).state.errorLog.value?.code ?? null)).toBeNull();
      expect(after.rowsOnSeries, JSON.stringify(after)).toBe(true);
      expect(after.drawn).toHaveLength(3);
      await page.context().close();
    });
  }
});

// The list, the stack rows and the drawn rings, each as ring names (a, b, c), in their order.
const order = async (page, { drawn = false } = {}) => {
  const now = await rings(page);
  const name = (text) => text.replace(/^.*ring/, '');
  const byKey = new Map(now.series.map((entry) => [entry.key, name(entry.label)]));
  return {
    list: now.series.map((entry) => name(entry.label)),
    rows: now.rows.map((row) => byKey.get(row.key) ?? `?${row.id}`),
    ...(drawn ? { drawn: now.drawnRows.map(name) } : {})
  };
};
const one = (names) => ({ list: names, rows: names });
const settleStep = (page) => page.evaluate(() => window.__GBDRAW_HISTORY__.settlePendingIntent());
const click = async (page, label) => {
  // A stack row's buttons show with the Track stack open.
  const stack = page.locator('[data-track-slots-toggle]');
  if (label.startsWith('Circular track slot') && (await stack.getAttribute('aria-expanded')) !== 'true') {
    await stack.evaluate((element) => element.click());
  }
  const button = page.locator(`button[aria-label="${label}"]`).first();
  await expect(button).toBeEnabled();
  // The ring list and the stack rows sit in closed sections; the click is the button's own handler.
  await button.evaluate((element) => element.click());
  await settleStep(page);
};

test.describe('OV-3852: one ring order with Use custom stack on', () => {
  for (const [what, label] of [
    ['Move series', 'Move series inward'],
    ['a move of a ring\'s Track stack row', 'Circular track slot conservation_ringb Move outward']
  ]) {
    test(`${what} moves the list and the stack rows together, the figure draws that order, and Undo is one step`, async ({ browser }) => {
      const page = await loadRings(browser);
      expect(await order(page)).toEqual(one(['a', 'b', 'c']));
      const start = await undoCount(page);
      await click(page, label);
      expect(await order(page)).toEqual(one(['b', 'a', 'c']));
      expect(await undoCount(page)).toBe(start + 1);
      expect(await generate(page)).toEqual({ generated: true, error: null });
      expect(await order(page, { drawn: true })).toEqual({ ...one(['b', 'a', 'c']), drawn: ['b', 'a', 'c'] });
      await clickHistory(page, /^Undo/);
      await clickHistory(page, /^Undo/);
      expect(await order(page)).toEqual(one(['a', 'b', 'c']));
      await page.context().close();
    });
  }

  test('a Session whose stack drew its rings in another order than its list keeps the drawn order at Load', async ({ browser }, testInfo) => {
    let page = await loadRings(browser);
    // A Session an earlier version saved: the stack rows moved, its list kept (the stack drew the rows' order).
    await page.evaluate(async () => {
      const { state } = await import('./js/state.js');
      const slots = state.activeDrawing().adv.circular_track_slots;
      const at = (id) => slots.findIndex((slot) => slot.id === id);
      const [ringA] = slots.splice(at('conservation_ringa'), 1);
      slots.splice(at('conservation_ringc'), 0, ringA);
    });
    expect(await order(page)).toEqual({ list: ['a', 'b', 'c'], rows: ['b', 'a', 'c'] });
    const file = testInfo.outputPath('rows-moved.gbdraw');
    await download(page, 'Save Session', file);
    await page.context().close();
    page = await load(browser, file);
    await stubLosat(page);
    expect(await order(page)).toEqual(one(['b', 'a', 'c']));
    expect(await generate(page)).toEqual({ generated: true, error: null });
    expect(await order(page, { drawn: true })).toEqual({ ...one(['b', 'a', 'c']), drawn: ['b', 'a', 'c'] });
    await page.context().close();
  });
});
