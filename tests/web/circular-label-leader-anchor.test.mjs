import assert from 'node:assert/strict';
import test from 'node:test';

import { getPhasedCircularFeatureLine } from '../../gbdraw/web/js/app/feature-editor/label-actions.js';
import { installFakeSvgDom } from './fake-svg-dom.mjs';

installFakeSvgDom();
globalThis.CSS ||= { escape: (value) => String(value) };

// The leader layer of a Circular figure as render/groups/circular/labels.py draws it: a label's parts from the elbow,
// to the letters first, then back along its route to the feature. `bend` adds the part a radial leader runs straight
// out from its feature before it slants toward its label (OV-3841).
const LETTERS = { x: 40, y: -420 };
const ELBOW = { x: 36, y: -404 };
const BEND = { x: 10, y: -364 };
const FEATURE = { x: 9, y: -330 };
const line = (featureId, start, end) => (
  `<line data-label-feature-id="${featureId}" x1="${start.x}" y1="${start.y}" x2="${end.x}" y2="${end.y}" />`
);
const figure = ({ bend }) => new DOMParser().parseFromString([
  '<svg>',
  '<g id="label_leaders">',
  line('f1', ELBOW, LETTERS),
  ...(bend ? [line('f1', ELBOW, BEND), line('f1', BEND, FEATURE)] : [line('f1', ELBOW, FEATURE)]),
  line('f2', { x: 0, y: 0 }, { x: 1, y: 1 }),
  '</g>',
  '<g id="label_text"><text data-label-feature-id="f1">gene</text></g>',
  '</svg>'
].join(''), 'image/svg+xml').documentElement;

for (const bend of [false, true]) {
  test(`a Circular label's feature anchor is the end of its leader on the feature (${bend ? 'bent' : 'straight'} leader, OV-4290)`, () => {
    const svg = figure({ bend });
    const textEl = svg.querySelector('text');
    const featureLine = getPhasedCircularFeatureLine(svg, textEl);
    assert.ok(featureLine);
    assert.deepEqual(
      { x: Number(featureLine.getAttribute('x2')), y: Number(featureLine.getAttribute('y2')) },
      FEATURE
    );
  });
}
