// The house tooltip (utils/tooltip-placement.js) is centred on its anchor and moved
// sideways only as far as it takes to keep the shown tooltip 15 px inside the
// viewport: a short tooltip near a side stays over its anchor (a cut field's whole
// hint), and a 250 px help tip sits where it always did.
import test from 'node:test';
import assert from 'node:assert/strict';

const { placeTooltip } = await import('../../gbdraw/web/js/utils/tooltip-placement.js');

/** @param {number} left @param {number} width */
const anchorAt = (left, width) => ({ top: 400, bottom: 424, left, width });
const box = (offsetWidth, offsetHeight = 36) => ({ offsetWidth, offsetHeight });

test('a short tooltip near the left side stays centred over its anchor', () => {
  // A cut field at x 38-70 and its 76 px hint: centre 54, the tooltip spans 16-92.
  assert.equal(placeTooltip(anchorAt(38, 32), box(76), 1280).left, '54px');
});

test('a tooltip moves only as far as it takes to stay 15 px inside the viewport', () => {
  // A 250 px help tip near the left side: centre 125 + 15 = 140 px, as before.
  assert.equal(placeTooltip(anchorAt(76, 20), box(250), 1280).left, '140px');
  // A 76 px tooltip at the left edge: 38 + 15 = 53 px.
  assert.equal(placeTooltip(anchorAt(0, 20), box(76), 1280).left, '53px');
  // A 100 px tooltip at the right edge: 1000 - 50 - 15 = 935 px.
  assert.equal(placeTooltip(anchorAt(980, 20), box(100), 1000).left, '935px');
  // Before it is shown it has no size, and only the 15 px gap applies.
  assert.equal(placeTooltip(anchorAt(0, 10), null, 1000).left, '15px');
});

test('a tooltip wider than the room between the 15 px gaps is centred in the viewport', () => {
  // The whole of a cut record ID at a 390 px phone width: its box is 390 - 16 = 374 px, so 8 px stay on each side.
  assert.equal(placeTooltip(anchorAt(10, 100), box(374), 390).left, '195px');
  assert.equal(placeTooltip(anchorAt(300, 80), box(374), 390).left, '195px');
});

test('a tooltip sits above its anchor, or below it near the top or where it does not fit above', () => {
  assert.deepEqual(placeTooltip(anchorAt(500, 20), box(100), 1280), { top: '388px', left: '510px', transform: 'translate(-50%, -100%)' });
  assert.equal(placeTooltip({ top: 40, bottom: 60, left: 500, width: 20 }, box(100), 1280).top, '72px');
  assert.equal(placeTooltip({ top: 100, bottom: 120, left: 500, width: 20 }, box(100, 90), 1280).transform, 'translate(-50%, 0)');
});
