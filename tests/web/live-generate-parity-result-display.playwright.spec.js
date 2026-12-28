// PD-OI-066 (R1, R3): a Result displayed after its intent changed shows what the
// next Generate draws. The matrix of edit kinds is in
// live-generate-parity.playwright.spec.js; this part is its own file so that the
// functional CI shards can balance it (docs/internal/SELECTIVE_CI.md
// "Functional shards").
const { expect } = require('@playwright/test');
const { evaluateWithRetainedPromise, installPageProbe, warmAppTest: test } = require('./helpers/app-lifecycle.cjs');
const { expectLiveEqualsGenerate, settleLive, showResult } = require('./helpers/live-generate-parity.cjs');
const { download, load } = require('./helpers/mode-transition.cjs');
const { circularFileInput } = require('./helpers/circular-inputs.cjs');
const {
  SINGLE_FIXTURE, addColorRule, generate, history, holdRerenders, open, openBothDrawings, otherMode, popupEdit, releaseRerenders,
  rerenderHeld, resetFromOtherDrawing, resetKeepingLabelSettings, setAutoReflow, showNoLabels, switchDrawing
} = require('./helpers/live-generate-parity-steps.cjs');

test.describe.configure({ retries: 0 });

// OV-2293: when a displayed Result asks for the rerender. A drawn label edit left
// its drawing while the Result was not shown, on a feature that Result draws, or
// a feature it lacks is drawn again; once, with Auto Reflow on or off. Nothing
// else: an edit the Result followed live, or that another Result draws, needs no
// Python run at the display.
test.describe('a Result displayed after its intent changed', () => {
  const BATCH_FEATURE = { biological_feature_id: 'f5aa08bf5', record_idx: 1 };
  const rerenderRequests = (page) => page.evaluate(async () => {
    const { state } = await import('/gbdraw/web/js/state.js');
    return state.labelReflowRequestSeq.value + state.labelReflowForceRequestSeq.value;
  });
  const expectNoRerenderOfDisplay = async (page, display) => {
    await settleLive(page);
    const before = await rerenderRequests(page);
    await display();
    await settleLive(page);
    expect(await rerenderRequests(page), 'the display asks for no rerender').toBe(before);
  };
  const failRerenders = (page) => installPageProbe(page, () => {
    window.__GBDRAW_TEST_HOOKS__ ||= {};
    window.__GBDRAW_TEST_HOOKS__.beforeDiagramGenerationResponse = () => { throw new Error('forced rerender failure'); };
    return () => { delete window.__GBDRAW_TEST_HOOKS__.beforeDiagramGenerationResponse; };
  });
  const allowRerenders = (page) => page.evaluate(() => { delete window.__GBDRAW_TEST_HOOKS__.beforeDiagramGenerationResponse; });
  const saveAndLoad = async (page, browser, testInfo, name) => {
    const saved = testInfo.outputPath(`${name}.gbdraw`);
    await download(page, 'Save Session', saved, { title: '' });
    return load(browser, saved);
  };

  for (const reflow of ['off', 'on']) {
    const flag = `Auto Reflow ${reflow}`;
    // Auto Reflow is read only where a live label edit asks for the label reflow
    // (label-actions.js `queueLabelReflow`) and by the watcher that runs it. The
    // families under `flagInert` make every such edit before their last Generate,
    // whose bytes do not depend on it, and none after it, so they run with Auto
    // Reflow off only; the families around them, which edit live or Undo a
    // Generate after it, run with both values. The pull-request random walk
    // draws every edit kind in both states.
    const flagInert = reflow === 'off';
    test(`a label text cleared live after a Generate asks for no rerender at a Result switch (${flag})`, async ({ page }) => {
      test.setTimeout(240_000);
      await open(page, { mode: 'circular', results: 'batch', reflow });
      await showResult(page, 1);
      await popupEdit(page, BATCH_FEATURE, { labelText: 'walk label' });
      await generate(page);
      await showResult(page, 1);
      await popupEdit(page, BATCH_FEATURE, { labelText: '' });
      await expectNoRerenderOfDisplay(page, () => showResult(page, 0));
      await expectNoRerenderOfDisplay(page, () => showResult(page, 1));
      await expectLiveEqualsGenerate(page, { label: 'the text cleared on its own Result, then a Result switch and back' });
    });
    test(`a live visibility edit asks for no rerender at a Result switch (${flag})`, async ({ page }) => {
      test.setTimeout(240_000);
      await open(page, { mode: 'circular', results: 'batch', reflow });
      await showResult(page, 1);
      await popupEdit(page, BATCH_FEATURE, { visibility: 'off' });
      await expectNoRerenderOfDisplay(page, () => showResult(page, 0));
      await expectNoRerenderOfDisplay(page, () => showResult(page, 1));
    });
    test(`an Undo of a live label text and of its Generate asks for no rerender at a Result switch (${flag})`, async ({ page }) => {
      test.setTimeout(240_000);
      await open(page, { mode: 'circular', results: 'batch', reflow });
      await showResult(page, 1);
      await popupEdit(page, BATCH_FEATURE, { labelText: 'walk label' });
      await generate(page);
      await history(page, 'undo');
      await history(page, 'undo');
      await settleLive(page);
      const shown = await page.evaluate(() => window.__GBDRAW_APP__.selectedResultIndex);
      await expectNoRerenderOfDisplay(page, () => showResult(page, shown === 0 ? 1 : 0));
    });
    // With Auto Reflow off the bytes hold the source text beside the edit, so the
    // display projects it. With it on, Python drew the edit: the display draws again.
    test(`an Undo of a live label text while another Result is shown shows what Generate draws (${flag})`, async ({ page }) => {
      test.setTimeout(240_000);
      await open(page, { mode: 'circular', results: 'batch', reflow });
      await showResult(page, 1);
      await popupEdit(page, BATCH_FEATURE, { labelText: 'x' });
      await settleLive(page);
      await showResult(page, 0);
      await history(page, 'undo');
      if (reflow === 'off') await expectNoRerenderOfDisplay(page, () => showResult(page, 1));
      else await showResult(page, 1);
      await expectLiveEqualsGenerate(page, { label: 'an Undo of a live text while another Result was shown' });
    });
    for (const mode of ['linear', 'circular']) {
      const feature = 'FL1';
      const both = `${mode}, ${flag}`;
      test(`a Save and Load with a label text cleared after the Generate asks for no rerender at the switch (${both})`, async ({ page, browser }, testInfo) => {
        test.setTimeout(240_000);
        await openBothDrawings(page, { mode, results: 'single', reflow });
        await popupEdit(page, feature, { labelText: 'walk label' });
        await generate(page);
        await popupEdit(page, feature, { labelText: '' });
        await settleLive(page);
        await switchDrawing(page, otherMode(mode));
        const loaded = await saveAndLoad(page, browser, testInfo, 'cleared-label');
        await expectNoRerenderOfDisplay(loaded, () => switchDrawing(loaded, mode));
        await loaded.context().close();
      });
      if (flagInert) {
        test(`Save and Load after Reset Settings from the other drawing draws the hidden feature when its Result is shown (${both})`, async ({ page, browser }, testInfo) => {
          test.setTimeout(240_000);
          await openBothDrawings(page, { mode, results: 'single', reflow });
          await popupEdit(page, 'FL2', { visibility: 'off' });
          await generate(page);
          await switchDrawing(page, otherMode(mode));
          await resetKeepingLabelSettings(page);
          const loaded = await saveAndLoad(page, browser, testInfo, 'reset-saved');
          await switchDrawing(loaded, mode);
          await expectLiveEqualsGenerate(loaded, { label: 'Reset, Save, Load, then the other drawing' });
          await loaded.context().close();
        });
        // The Result's text records a renamed label's text before the Web renamed it (OV-3848), so the loaded
        // drawing shows the reset label text without a rerender, as it does without the Save and as Generate draws it.
        test(`Save and Load after Reset Settings from the other drawing show the reset label text as Generate draws it (${both})`, async ({ page, browser }, testInfo) => {
          test.setTimeout(240_000);
          await openBothDrawings(page, { mode, results: 'single', reflow });
          await popupEdit(page, feature, { labelText: 'walk label' });
          await generate(page);
          await switchDrawing(page, otherMode(mode));
          await resetKeepingLabelSettings(page);
          const loaded = await saveAndLoad(page, browser, testInfo, 'reset-saved-label');
          await expectNoRerenderOfDisplay(loaded, () => switchDrawing(loaded, mode));
          const drawnTexts = () => loaded.evaluate(() => [...window.__GBDRAW_APP__.svgContainer.querySelectorAll('svg text[data-label-feature-id]')]
            .map((element) => element.textContent));
          const shownAfterLoad = await drawnTexts();
          expect(shownAfterLoad, 'the reset label text shows').not.toContain('walk label');
          await generate(loaded);
          expect(await drawnTexts(), 'Generate draws the same texts').toEqual(shownAfterLoad);
          await loaded.context().close();
        });
        test(`Reset Settings from the other drawing after a Load reaches a label text the Result draws (${both})`, async ({ page, browser }, testInfo) => {
          test.setTimeout(240_000);
          await openBothDrawings(page, { mode, results: 'single', reflow });
          await popupEdit(page, feature, { labelText: 'walk label' });
          await generate(page);
          await switchDrawing(page, otherMode(mode));
          const loaded = await saveAndLoad(page, browser, testInfo, 'reset-after-load-label');
          await resetKeepingLabelSettings(loaded);
          await switchDrawing(loaded, mode);
          await expectLiveEqualsGenerate(loaded, { label: 'a label text in a loaded Result, then Reset from the other drawing' });
          await loaded.context().close();
        });
      }
      test(`an Undo of a color rule step keeps what a later Reset from the other drawing asks of the Result (${both})`, async ({ page }) => {
        test.setTimeout(240_000);
        await openBothDrawings(page, { mode, results: 'single', reflow });
        await popupEdit(page, feature, { labelText: 'walk label' });
        await generate(page);
        await addColorRule(page, { feat: 'CDS', qual: 'locus_tag', val: '^FL2$', color: '#2a9d8f', cap: 'beta' });
        await settleLive(page);
        await history(page, 'undo');
        await settleLive(page);
        await resetFromOtherDrawing(page, mode);
        await expectLiveEqualsGenerate(page, { label: 'a checkpoint Undo, then Reset from the other drawing' });
      });
      if (flagInert) {
        test(`an Undo of Reset Settings from the other drawing after its Result was shown draws the edit again (${both})`, async ({ page }) => {
          test.setTimeout(240_000);
          await openBothDrawings(page, { mode, results: 'single', reflow });
          await popupEdit(page, feature, { labelText: 'walk label' });
          await generate(page);
          await resetFromOtherDrawing(page, mode);
          await settleLive(page);
          await switchDrawing(page, otherMode(mode));
          await history(page, 'undo');
          await settleLive(page);
          await switchDrawing(page, mode);
          await expectLiveEqualsGenerate(page, { label: 'an Undo of the Reset after the Result was shown' });
        });
        test(`an Undo of Reset Settings before its Result was shown asks for no rerender (${both})`, async ({ page }) => {
          test.setTimeout(240_000);
          await openBothDrawings(page, { mode, results: 'single', reflow });
          await popupEdit(page, feature, { labelText: 'walk label' });
          await generate(page);
          await switchDrawing(page, otherMode(mode));
          await resetKeepingLabelSettings(page);
          await settleLive(page);
          await history(page, 'undo');
          await expectNoRerenderOfDisplay(page, () => switchDrawing(page, mode));
        });
        for (const [name, text] of [['blank', ''], ['edited', 'bulk label']]) {
          test(`Reset Settings from the other drawing after a Label TSV ${name} text and a Generate shows what Generate draws (${both})`, async ({ page }) => {
            test.setTimeout(240_000);
            await openBothDrawings(page, { mode, results: 'single', reflow });
            await evaluateWithRetainedPromise(page, (bulkText) => window.__GBDRAW_APP__.loadLabelOverrideTable({
              target: { files: [new File([`*\t*\tlabel\t^alpha protein$\t${bulkText}\n`], 'labels.tsv', { type: 'text/plain' })] }
            }), text);
            await settleLive(page);
            await generate(page);
            await resetFromOtherDrawing(page, mode);
            await expectLiveEqualsGenerate(page, { label: `a Label TSV ${name} text, then Reset from the other drawing` });
          });
        }
        for (const [name, edit] of [['hidden feature', { visibility: 'off' }], ['label text', { labelText: 'walk label' }]]) {
          test(`a rerender that failed on a display does not run again at the next display (${name}, ${both})`, async ({ page }) => {
            test.setTimeout(240_000);
            await openBothDrawings(page, { mode, results: 'single', reflow });
            await popupEdit(page, 'FL2', edit);
            await generate(page);
            await switchDrawing(page, otherMode(mode));
            await resetKeepingLabelSettings(page);
            await failRerenders(page);
            const before = await rerenderRequests(page);
            await switchDrawing(page, mode);
            await expect.poll(() => rerenderRequests(page), 'the display asks once').toBe(before + 1);
            await settleLive(page);
            await allowRerenders(page);
            expect(await page.evaluate(() => window.__GBDRAW_APP__.labelReflowLastError), 'the failure is reported').not.toBeNull();
            await switchDrawing(page, otherMode(mode));
            await expectNoRerenderOfDisplay(page, () => switchDrawing(page, mode));
          });
        }
      }
    }
    test(`Reset Settings with a Result an Undo of a later Generate returned reaches what its bytes drew (${flag})`, async ({ page }) => {
      test.setTimeout(240_000);
      await open(page, { mode: 'circular', results: 'batch', reflow });
      await showResult(page, 1);
      await popupEdit(page, BATCH_FEATURE, { visibility: 'off' });
      await generate(page);
      await generate(page);
      await history(page, 'undo');
      await settleLive(page);
      await showResult(page, 0);
      await resetKeepingLabelSettings(page);
      await showResult(page, 1);
      await expectLiveEqualsGenerate(page, { label: 'a hide in a Result an Undo of a Generate returned' });
    });
    test(`Reset Settings with a label text in a Result an Undo of a later Generate returned shows what Generate draws (${flag})`, async ({ page }) => {
      test.setTimeout(240_000);
      await open(page, { mode: 'circular', results: 'batch', reflow });
      await showResult(page, 1);
      await popupEdit(page, BATCH_FEATURE, { labelText: 'walk label' });
      await generate(page);
      await generate(page);
      await history(page, 'undo');
      await settleLive(page);
      await showResult(page, 0);
      await resetKeepingLabelSettings(page);
      await showResult(page, 1);
      await expectLiveEqualsGenerate(page, { label: 'a label text in a Result an Undo of a Generate returned' });
    });
    // The Result an Undo of a Generate returns keeps the record of what it was
    // drawn with, so the label text Reset took away asks for the rerender.
    test(`an Undo of a Generate that replaced an unshown Result holding a label text shows what Generate draws (${flag})`, async ({ page }) => {
      test.setTimeout(240_000);
      await open(page, { mode: 'circular', results: 'batch', reflow });
      await showResult(page, 1);
      await popupEdit(page, BATCH_FEATURE, { labelText: 'walk label' });
      await generate(page);
      await showResult(page, 0);
      await resetKeepingLabelSettings(page);
      await settleLive(page);
      await generate(page);
      await history(page, 'undo');
      await settleLive(page);
      // That Undo returns the state Reset wrote.
      await setAutoReflow(page, reflow === 'on');
      await showResult(page, 1);
      await expectLiveEqualsGenerate(page, { label: 'a Result an Undo of a Generate returned, its edit gone before that Generate' });
    });
    // Reset's own redraw rewrites Result 1 before the later Generate, so the Undo
    // of that Generate brings no stale Label On. Only a label text stays there.
    test(`Reset's redraw of a Result holding Label visibility On leaves the Undo of the later Generate no stale label (${flag})`, async ({ page }) => {
      test.setTimeout(240_000);
      await open(page, { mode: 'circular', results: 'batch', reflow });
      await showResult(page, 1);
      await showNoLabels(page);
      await popupEdit(page, BATCH_FEATURE, { labelVisibility: 'on' });
      await generate(page);
      await showResult(page, 0);
      await resetKeepingLabelSettings(page);
      await settleLive(page);
      await generate(page);
      await history(page, 'undo');
      await settleLive(page);
      // That Undo returns the state Reset wrote.
      await setAutoReflow(page, reflow === 'on');
      await showResult(page, 1);
      await expectLiveEqualsGenerate(page, { label: 'a Label On in a Result an Undo of a Generate returned' });
    });
    // In the drawing shown at the Reset, Reset's redraw applies Label visibility to a
    // batch Result; a failed Reset redraw leaves that to the display's own redraw.
    if (flagInert) {
      for (const [name, change] of [['Off', { labelVisibility: 'off' }], ['On', { labelVisibility: 'on' }]]) {
        test(`Reset Settings in the same drawing shows a batch Result holding Label visibility ${name} as Generate draws it (${flag})`, async ({ page }) => {
          test.setTimeout(240_000);
          await open(page, { mode: 'circular', results: 'batch', reflow });
          await showResult(page, 1);
          if (name === 'On') await showNoLabels(page);
          await popupEdit(page, BATCH_FEATURE, change);
          await generate(page);
          await showResult(page, 0);
          await resetKeepingLabelSettings(page);
          await settleLive(page);
          await showResult(page, 1);
          await expectLiveEqualsGenerate(page, { label: `Label ${name} in a Result shown after Reset Settings with its drawing shown` });
        });
      }
    }
    test(`an Undo of a Generate that replaced an unshown Result without a hidden feature draws the feature (${flag})`, async ({ page }) => {
      test.setTimeout(240_000);
      await open(page, { mode: 'circular', results: 'batch', reflow });
      await showResult(page, 1);
      await popupEdit(page, BATCH_FEATURE, { visibility: 'off' });
      await generate(page);
      await showResult(page, 0);
      await resetKeepingLabelSettings(page);
      await settleLive(page);
      await generate(page);
      await history(page, 'undo');
      await settleLive(page);
      // That Undo returns the state Reset wrote.
      await setAutoReflow(page, reflow === 'on');
      await showResult(page, 1);
      await expectLiveEqualsGenerate(page, { label: 'a hide in a Result an Undo of a Generate returned, gone before that Generate' });
    });
    if (flagInert) {
      for (const [name, change] of [['hidden feature', { visibility: 'off' }], ['label text', { labelText: 'walk label' }]]) {
        test(`a rerender that failed on a Result display does not run again at the next display (${name}, ${flag})`, async ({ page }) => {
          test.setTimeout(240_000);
          await open(page, { mode: 'circular', results: 'batch', reflow });
          await showResult(page, 1);
          await popupEdit(page, BATCH_FEATURE, change);
          await generate(page);
          await showResult(page, 0);
          await resetKeepingLabelSettings(page);
          await settleLive(page);
          await failRerenders(page);
          const before = await rerenderRequests(page);
          await showResult(page, 1);
          await expect.poll(() => rerenderRequests(page), 'the display asks once').toBe(before + 1);
          await settleLive(page);
          await allowRerenders(page);
          expect(await page.evaluate(() => window.__GBDRAW_APP__.labelReflowLastError), 'the failure is reported').not.toBeNull();
          await expectNoRerenderOfDisplay(page, () => showResult(page, 0));
          await expectNoRerenderOfDisplay(page, () => showResult(page, 1));
        });
      }
    }
    test(`a rerender that failed on an edit does not run again when another batch Result is displayed (${flag})`, async ({ page }) => {
      test.setTimeout(240_000);
      await open(page, { mode: 'circular', results: 'batch', reflow });
      await showResult(page, 1);
      await failRerenders(page);
      await popupEdit(page, BATCH_FEATURE, { labelVisibility: 'off' });
      await popupEdit(page, BATCH_FEATURE, { labelVisibility: 'default' });
      await settleLive(page);
      await allowRerenders(page);
      await expectNoRerenderOfDisplay(page, () => showResult(page, 0));
    });
  }
  // A Load alone moves no label of a cropped Result: its features outside the crop ask nothing.
  test('a switch to a cropped Result a Load restored asks for no rerender', async ({ page, browser }, testInfo) => {
    test.setTimeout(240_000);
    await open(page, { mode: 'linear', results: 'single', reflow: 'off' });
    await page.evaluate(() => { Object.assign(window.__GBDRAW_APP__.linearSeqs[0], { region_start: 1, region_end: 1000 }); });
    await generate(page);
    await switchDrawing(page, 'circular');
    await circularFileInput(page, 'gb').setInputFiles(SINGLE_FIXTURE);
    await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length), { timeout: 60_000 }).toBeGreaterThan(0);
    await settleLive(page);
    await generate(page);
    const loaded = await saveAndLoad(page, browser, testInfo, 'cropped');
    await expectNoRerenderOfDisplay(loaded, () => switchDrawing(loaded, 'linear'));
    await loaded.context().close();
  });
  // Undo or Redo back to Label visibility On, on a figure that lacks the label:
  // only a rerender can draw it (OV-2413). The rerender of the step drew it, and
  // History holds that figure on the step's side, so the Undo or Redo shows it at
  // once, with no rerender.
  for (const mode of ['linear', 'circular']) {
    const labelsNoneOn = async (page) => {
      await open(page, { mode, results: 'single', reflow: 'off' });
      await showNoLabels(page);
      await popupEdit(page, 'FL1', { labelVisibility: 'on' });
      await settleLive(page);
    };
    // The labels of FL1 the figure shows when the step returns, with rerenders held.
    const stepAtOnce = async (page, step) => {
      const before = await rerenderRequests(page);
      await holdRerenders(page);
      const labels = await evaluateWithRetainedPromise(page, async (name) => {
        await window.__GBDRAW_HISTORY__[name]();
        await window.Vue.nextTick();
        const app = window.__GBDRAW_APP__;
        const id = app.extractedFeatures.find((feature) => feature.locus_tag === 'FL1').svg_id;
        return [...app.svgContainer.querySelector('svg').querySelectorAll(`text[data-label-feature-id="${CSS.escape(id)}"]`)]
          .filter((label) => !label.closest('[display="none"]')).map((label) => label.textContent);
      }, step);
      await releaseRerenders(page);
      expect(await rerenderRequests(page), `${step}: no rerender`).toBe(before);
      return labels;
    };
    test(`an Undo back to Label visibility On draws the label at once (${mode})`, async ({ page }) => {
      test.setTimeout(240_000);
      await labelsNoneOn(page);
      await popupEdit(page, 'FL1', { labelVisibility: 'default' });
      await settleLive(page);
      expect((await stepAtOnce(page, 'undo')).length, 'the Undo shows the label').toBeGreaterThan(0);
      await expectLiveEqualsGenerate(page, { label: 'an Undo back to On' });
    });
    test(`a Redo of Label visibility On draws the label at once (${mode})`, async ({ page }) => {
      test.setTimeout(240_000);
      await labelsNoneOn(page);
      expect(await stepAtOnce(page, 'undo'), 'the Undo shows no label').toEqual([]);
      expect((await stepAtOnce(page, 'redo')).length, 'the Redo shows the label').toBeGreaterThan(0);
      await expectLiveEqualsGenerate(page, { label: 'a Redo of On' });
    });
  }
  // Text typed in the Features list stays through a rerender, as in the popup.
  test('text typed in the Features list label input survives a rerender', async ({ page }) => {
    test.setTimeout(180_000);
    await open(page, { mode: 'linear', results: 'single', reflow: 'on' });
    await page.getByRole('button', { name: 'Editor', exact: true }).click();
    await page.evaluate(() => {
      const app = window.__GBDRAW_APP__;
      app.featurePanelTab = 'features';
      app.featureListExpandedId = app.filteredFeatures.find((feature) => feature.locus_tag === 'FL2').id;
    });
    const input = page.locator('[data-feature-list-editor] input[type="text"]');
    await input.waitFor();
    await holdRerenders(page);
    const edit = popupEdit(page, 'FL1', { labelText: 'held FL1' });
    await rerenderHeld(page);
    await page.evaluate(() => {
      const app = window.__GBDRAW_APP__;
      app.featureListExpandedId = app.filteredFeatures.find((feature) => feature.locus_tag === 'FL2').id;
    });
    await input.click();
    await page.keyboard.press('Control+A');
    await page.keyboard.type('typed in the list');
    await releaseRerenders(page);
    await edit;
    await expect(input).toHaveValue('typed in the list');
    await input.blur();
    await page.evaluate(() => window.__GBDRAW_APP__.handleLabelTextScopeChoice('single'));
    await settleLive(page);
    expect(await page.evaluate(() => window.__GBDRAW_APP__.getEditableLabelByFeatureId(
      window.__GBDRAW_APP__.extractedFeatures.find((feature) => feature.locus_tag === 'FL2').svg_id).text)).toBe('typed in the list');
    await expectLiveEqualsGenerate(page, { label: 'the text typed during a rerender' });
  });
});
