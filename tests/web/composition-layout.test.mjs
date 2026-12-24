import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';

import {
  applyCompositionEdit,
  applyCompositionUserDeltas,
  bindCompositionMetadata,
  COMPOSITION_METADATA_ATTRIBUTE,
  COMPOSITION_ROLE_ATTRIBUTE,
  COMPOSITION_SCHEMA_ATTRIBUTE,
  CompositionMetadataError,
  compositionUserDeltas,
  materializeRecordTranslations,
  normalizeLegacyComposition,
  parseCompositionMetadata,
  planComposition,
  replanCompositionMetadata,
  resetCompositionUserDeltas
} from '../../gbdraw/web/js/app/legend-layout/composition-actions.js';
import {
  prependTranslate,
  readLeadingTranslate,
  replaceLeadingTranslate
} from '../../gbdraw/web/js/services/svg-transform.js';

// The resolver port when no feature read again gives an anchor's drawn ID.
const noDrawnIds = () => [];

class FakeElement {
  constructor({ tagName = 'g', id = '', attributes = {}, bbox = { x: 0, y: 0, width: 1, height: 1 } } = {}) {
    this.tagName = tagName;
    this.id = id;
    this.attributes = new Map(Object.entries(attributes));
    if (id) this.attributes.set('id', id);
    this.children = [];
    this.bbox = { ...bbox };
    this.style = {};
  }

  appendChild(child) {
    this.children.push(child);
    return child;
  }

  getAttribute(name) {
    return this.attributes.has(name) ? this.attributes.get(name) : null;
  }

  setAttribute(name, value) {
    this.attributes.set(name, String(value));
    if (name === 'id') this.id = String(value);
  }

  removeAttribute(name) {
    this.attributes.delete(name);
  }

  hasAttribute(name) {
    return this.attributes.has(name);
  }

  getBBox() {
    return { ...this.bbox };
  }

  querySelectorAll(selector) {
    const roleMatch = selector.match(/^\[data-gbdraw-composition-role="([^"]+)"\]$/);
    const attributeMatch = selector.match(/^\[([^=\]]+)\]$/);
    const matches = [];
    const visit = (node) => {
      if (roleMatch && node.getAttribute(COMPOSITION_ROLE_ATTRIBUTE) === roleMatch[1]) matches.push(node);
      if (attributeMatch && node.getAttribute(attributeMatch[1]) !== null) matches.push(node);
      node.children.forEach(visit);
    };
    this.children.forEach(visit);
    return matches;
  }

  getElementById(id) {
    let match = null;
    const visit = (node) => {
      if (match) return;
      if (node.id === id) match = node;
      node.children.forEach(visit);
    };
    this.children.forEach(visit);
    return match;
  }
}

const targetPayload = (role, automaticTranslation, boundsKey, bounds) => ({
  automaticTranslation,
  [boundsKey]: bounds,
  role,
  selector: `[data-gbdraw-composition-role="${role}"]`
});
const compositionSpacing = {
  dockGapPx: 24,
  edgePaddingPx: 16,
  overlayClearancePx: 8,
  stackGapPx: 20,
  titleGapPx: 20
};
const overlayPolicy = {
  candidateScoreOrder: [
    'totalAnchorDistance',
    'xAnchorDistance',
    'yAnchorDistance',
    'nearEdgeX',
    'nearEdgeY'
  ],
  canvasGrowthCandidateOrder: ['horizontal', 'vertical'],
  canvasGrowthScoreOrder: ['addedArea', 'addedExtent', 'candidateOrder'],
  quadrantBoundaryRatio: 0.5
};
const legendReflow = {
  colorRectSize: 14,
  lineHeight: 24,
  textXOffset: 22
};

const schemaOneSvg = () => {
  const metadata = {
    legend: targetPayload('legend', [142, 91], 'localBounds', { x: -2, y: -5, width: 30, height: 20 }),
    legendReflow,
    legendSide: 'right',
    overlayObstacles: [],
    overlayPolicy,
    primary: targetPayload('primary', [6, 36], 'finalBounds', { x: 16, y: 56, width: 100, height: 80 }),
    spacing: compositionSpacing,
    title: targetPayload('title', [41, 26], 'localBounds', { x: -5, y: -10, width: 60, height: 20 }),
    titleSide: 'top'
  };
  const svg = new FakeElement({
    tagName: 'svg',
    attributes: {
      [COMPOSITION_SCHEMA_ATTRIBUTE]: '1',
      [COMPOSITION_METADATA_ATTRIBUTE]: JSON.stringify(metadata),
      viewBox: '0 0 186 132',
      width: '186px',
      height: '132px'
    }
  });
  const primaryA = new FakeElement({
    id: 'primary-a',
    attributes: {
      [COMPOSITION_ROLE_ATTRIBUTE]: 'primary',
      transform: 'translate(10,33) scale(2) rotate(5) matrix(1 0 0 1 3 4)'
    }
  });
  const primaryB = new FakeElement({
    id: 'primary-b',
    attributes: {
      [COMPOSITION_ROLE_ATTRIBUTE]: 'primary',
      transform: 'translate(6,36) matrix(1 0 0 1 8 9) translate(2e1,-4)'
    }
  });
  const legend = new FakeElement({
    id: 'legend',
    attributes: {
      [COMPOSITION_ROLE_ATTRIBUTE]: 'legend',
      transform: 'translate(149,96) rotate(2)'
    },
    bbox: { x: -2, y: -5, width: 30, height: 20 }
  });
  const title = new FakeElement({
    id: 'plot_title',
    attributes: {
      [COMPOSITION_ROLE_ATTRIBUTE]: 'title',
      transform: 'translate(39,30) scale(.9)'
    },
    bbox: { x: -5, y: -10, width: 60, height: 20 }
  });
  svg.appendChild(primaryA);
  svg.appendChild(primaryB);
  svg.appendChild(legend);
  svg.appendChild(title);
  return { svg, metadata, primaryA, primaryB, legend, title };
};

assert.deepEqual(readLeadingTranslate('translate(1e2,-2.5E+1) scale(2)'), {
  found: true,
  x: 100,
  y: -25,
  prefix: '',
  tail: ' scale(2)'
});
assert.equal(
  replaceLeadingTranslate(
    'translate(1e2,-2.5E+1) scale(2) rotate(5) matrix(1 0 0 1 3 4) translate(.2 4e1)',
    7,
    -8
  ),
  'translate(7,-8) scale(2) rotate(5) matrix(1 0 0 1 3 4) translate(.2 4e1)'
);
assert.equal(prependTranslate('scale(2) translate(3,4)', 0, 0), 'translate(0,0) scale(2) translate(3,4)');

const rightPlan = planComposition({
  primaryBounds: { x: 10, y: 20, width: 100, height: 80 },
  legendBounds: { x: -2, y: -5, width: 30, height: 20 },
  legendSide: 'right',
  spacing: compositionSpacing,
  overlayPolicy
});
assert.deepEqual(rightPlan.placements.primary, {
  automaticTranslation: [6, -4],
  finalBounds: { x: 16, y: 16, width: 100, height: 80 }
});
assert.deepEqual(rightPlan.placements.legend, {
  automaticTranslation: [142, 51],
  finalBounds: { x: 140, y: 46, width: 30, height: 20 }
});
assert.equal(rightPlan.width, 186);
assert.equal(rightPlan.height, 112);

const stackedPlan = planComposition({
  primaryBounds: { x: 10, y: 20, width: 100, height: 80 },
  legendBounds: { x: -2, y: -5, width: 30, height: 20 },
  legendSide: 'top',
  titleBounds: { x: -5, y: -10, width: 60, height: 20 },
  titleSide: 'top',
  spacing: compositionSpacing,
  overlayPolicy
});
assert.deepEqual(stackedPlan.placements.primary.finalBounds, { x: 16, y: 100, width: 100, height: 80 });
assert.deepEqual(stackedPlan.placements.legend.finalBounds, { x: 51, y: 56, width: 30, height: 20 });
assert.deepEqual(stackedPlan.placements.title.finalBounds, { x: 36, y: 16, width: 60, height: 20 });
assert.deepEqual([stackedPlan.width, stackedPlan.height], [132, 196]);

// A corner Legend keeps its corner's height (PD-OI-2224): it slides sideways past the obstacle in its row.
const overlayPlan = planComposition({
  primaryBounds: { x: 0, y: 0, width: 100, height: 100 },
  legendBounds: { x: 0, y: 0, width: 20, height: 20 },
  legendSide: 'upper_left',
  overlayObstacles: [{ x: 0, y: 0, width: 30, height: 30 }],
  spacing: compositionSpacing,
  overlayPolicy
});
assert.deepEqual(overlayPlan.placements.legend.finalBounds, { x: 54, y: 16, width: 20, height: 20 });
const lowerOverlayPlan = planComposition({
  primaryBounds: { x: 0, y: 0, width: 100, height: 100 },
  legendBounds: { x: 0, y: 0, width: 20, height: 20 },
  legendSide: 'lower_right',
  overlayObstacles: [{ x: 70, y: 70, width: 30, height: 30 }],
  spacing: compositionSpacing,
  overlayPolicy
});
assert.deepEqual(lowerOverlayPlan.placements.legend.finalBounds, { x: 58, y: 96, width: 20, height: 20 });
// The quadrant boundary leaves no room past the obstacle, so the Legend moves outward at its height.
const narrowQuadrantOverlayPlan = planComposition({
  primaryBounds: { x: 0, y: 0, width: 100, height: 100 },
  legendBounds: { x: 0, y: 0, width: 20, height: 20 },
  legendSide: 'upper_left',
  overlayObstacles: [{ x: 0, y: 0, width: 30, height: 30 }],
  spacing: compositionSpacing,
  overlayPolicy: { ...overlayPolicy, quadrantBoundaryRatio: 0.25 }
});
assert.equal(narrowQuadrantOverlayPlan.width, 160);
assert.equal(narrowQuadrantOverlayPlan.height, 132);
assert.deepEqual(narrowQuadrantOverlayPlan.placements.primary.finalBounds, {
  x: 44, y: 16, width: 100, height: 100
});
assert.deepEqual(narrowQuadrantOverlayPlan.placements.legend.finalBounds, { x: 16, y: 16, width: 20, height: 20 });
// The recorded score orders no longer choose anything: with the height fixed, every order is the distance from
// the corner, so permuted orders place the Legend where Python's do.
const permutedOrders = {
  ...overlayPolicy,
  candidateScoreOrder: ['xAnchorDistance', 'yAnchorDistance', 'totalAnchorDistance', 'nearEdgeX', 'nearEdgeY'],
  canvasGrowthCandidateOrder: ['vertical', 'horizontal'],
  canvasGrowthScoreOrder: ['addedExtent', 'addedArea', 'candidateOrder']
};
for (const overlayObstacles of [
  [{ x: 0, y: 0, width: 10, height: 20 }],
  [{ x: 0, y: 0, width: 100, height: 10 }]
]) {
  const orderArguments = {
    primaryBounds: { x: 0, y: 0, width: 100, height: 100 },
    legendBounds: { x: 0, y: 0, width: 20, height: 20 },
    legendSide: 'upper_left',
    overlayObstacles,
    spacing: compositionSpacing
  };
  const permuted = planComposition({ ...orderArguments, overlayPolicy: permutedOrders });
  const recorded = planComposition({ ...orderArguments, overlayPolicy });
  assert.deepEqual(
    [permuted.placements, permuted.width, permuted.height],
    [recorded.placements, recorded.width, recorded.height]
  );
}
assert.deepEqual(
  planComposition({
    primaryBounds: { x: 0, y: 0, width: 100, height: 100 },
    legendBounds: { x: 0, y: 0, width: 20, height: 20 },
    legendSide: 'upper_left',
    overlayObstacles: [{ x: 0, y: 0, width: 10, height: 20 }],
    spacing: compositionSpacing,
    overlayPolicy
  }).placements.legend.finalBounds,
  { x: 34, y: 16, width: 20, height: 20 }
);

// No room in the corner's row: the canvas grows sideways, even where growing it upward would add less area.
const growthScoreArguments = {
  primaryBounds: { x: 0, y: 0, width: 100, height: 10 },
  legendBounds: { x: 0, y: 0, width: 20, height: 20 },
  legendSide: 'upper_left',
  overlayObstacles: [{ x: 0, y: 0, width: 100, height: 10 }],
  spacing: compositionSpacing
};
const sidewaysGrowth = planComposition({
  ...growthScoreArguments,
  overlayPolicy
});
assert.deepEqual(sidewaysGrowth.placements.primary.finalBounds, {
  x: 44, y: 16, width: 100, height: 10
});
assert.deepEqual(sidewaysGrowth.placements.legend.finalBounds, { x: 16, y: 16, width: 20, height: 20 });
// The Legend leaves the primary only as far as the obstacles in its row need.
const partialGrowth = planComposition({
  primaryBounds: { x: 0, y: 0, width: 200, height: 120 },
  legendBounds: { x: 0, y: 0, width: 50, height: 30 },
  legendSide: 'upper_right',
  overlayObstacles: [{ x: 40, y: 25, width: 120, height: 70 }, { x: 150, y: 0, width: 20, height: 10 }],
  spacing: compositionSpacing,
  overlayPolicy
});
assert.deepEqual(partialGrowth.placements.legend.finalBounds, { x: 194, y: 16, width: 50, height: 30 });
assert.equal(partialGrowth.width, 260);
// OV-4584: only a Legend that fits inside the primary stays at its corner, as before PD-OI-2224; a larger one with its
// corner clear goes 8 px beside the primary at its corner's height (Python's
// test_corner_legend_larger_than_the_primary_never_stays_at_its_corner).
for (const [legendBounds, overlayObstacles] of [
  [{ x: 0, y: 0, width: 20, height: 150 }, [{ x: 40, y: 0, width: 60, height: 100 }]],
  [{ x: 0, y: 0, width: 150, height: 20 }, [{ x: 0, y: 40, width: 100, height: 60 }]],
  [{ x: 0, y: 0, width: 20, height: 150 }, []]
]) {
  for (const legendSide of ['upper_left', 'upper_right', 'lower_left', 'lower_right']) {
    const plan = planComposition({
      primaryBounds: { x: 0, y: 0, width: 100, height: 100 },
      legendBounds,
      legendSide,
      overlayObstacles,
      spacing: compositionSpacing,
      overlayPolicy
    });
    const legend = plan.placements.legend.finalBounds;
    const primary = plan.placements.primary.finalBounds;
    const label = `${legendSide} ${legendBounds.width}x${legendBounds.height}`;
    if (legendSide.startsWith('upper')) assert.equal(legend.y, primary.y, label);
    else assert.equal(legend.y + legend.height, primary.y + primary.height, label);
    if (legendSide.endsWith('left')) assert.equal(primary.x - (legend.x + legend.width), 8, label);
    else assert.equal(legend.x - (primary.x + primary.width), 8, label);
  }
}

{
  const { svg, primaryA, primaryB, legend, title } = schemaOneSvg();
  const before = svg.getAttribute(COMPOSITION_METADATA_ATTRIBUTE);
  const binding = bindCompositionMetadata(svg);
  assert.equal(binding.primary.targets.length, 2);
  assert.equal(svg.getAttribute(COMPOSITION_METADATA_ATTRIBUTE), before);
  assert.deepEqual(compositionUserDeltas(svg), {
    primary: [[4, -3], [0, 0]],
    legend: [7, 5],
    title: [-2, 4]
  });

  const next = applyCompositionEdit(svg, {
    legendSide: 'bottom',
    legendLocalBounds: { x: -2, y: -5, width: 80, height: 25 },
    titleLocalBounds: { x: -5, y: -10, width: 60, height: 20 }
  });
  assert.equal(next.metadata.legendSide, 'bottom');
  assert.deepEqual(compositionUserDeltas(svg), {
    primary: [[4, -3], [0, 0]],
    legend: [7, 5],
    title: [-2, 4]
  });
  assert.match(primaryA.getAttribute('transform'), /^translate\([^)]*\) scale\(2\) rotate\(5\) matrix/);
  assert.match(primaryB.getAttribute('transform'), /matrix\(1 0 0 1 8 9\) translate\(2e1,-4\)$/);
  assert.match(legend.getAttribute('transform'), / rotate\(2\)$/);
  assert.match(title.getAttribute('transform'), / scale\(\.9\)$/);
  assert.equal(svg.getAttribute('viewBox'), `0 0 ${next.metadata.primary.finalBounds.width + 32} ${Number.parseFloat(svg.getAttribute('height'))}`);
  assert.equal(svg.getAttribute('data-horizontal-viewbox'), null);
  assert.equal(svg.getAttribute('data-vertical-viewbox'), null);
}

{
  const { svg } = schemaOneSvg();
  const desired = {
    primary: [[8, 3], [-4, 2]],
    legend: [-6, 7],
    title: [9, -5]
  };
  assert.equal(applyCompositionUserDeltas(svg, desired).changed, true);
  assert.deepEqual(compositionUserDeltas(svg), desired);
  assert.equal(applyCompositionUserDeltas(svg, desired).changed, false);
}

{
  const { svg, primaryA, primaryB } = schemaOneSvg();
  primaryA.setAttribute('data-record-key', 'record-b');
  primaryA.setAttribute('data-record-translation-x', '100');
  primaryA.setAttribute('data-record-translation-y', '5');
  primaryB.setAttribute('data-record-key', 'record-a');
  primaryB.setAttribute('data-record-translation-x', '10');
  primaryB.setAttribute('data-record-translation-y', '2');
  assert.deepEqual(
    materializeRecordTranslations(svg, [], ['record-a', 'record-b'], null, noDrawnIds),
    [
      { recordKey: 'record-a', x: 10, y: 2 },
      { recordKey: 'record-b', x: 104, y: 2 }
    ]
  );

  primaryA.removeAttribute('data-record-translation-x');
  primaryA.removeAttribute('data-record-translation-y');
  primaryB.removeAttribute('data-record-translation-x');
  primaryB.removeAttribute('data-record-translation-y');
  assert.deepEqual(
    materializeRecordTranslations(
      svg,
      [
        { recordKey: 'record-a', x: 7, y: 8 },
        { recordKey: 'record-b', x: 20, y: 30 }
      ],
      ['record-a', 'record-b'],
      null,
      noDrawnIds
    ),
    [
      { recordKey: 'record-a', x: 7, y: 8 },
      { recordKey: 'record-b', x: 24, y: 27 }
    ]
  );
}

{
  const { svg, primaryA, primaryB } = schemaOneSvg();
  const unrelated = new FakeElement({
    id: 'comparison',
    attributes: {
      [COMPOSITION_ROLE_ATTRIBUTE]: 'primary',
      transform: 'translate(6,36) translate(999,999)'
    }
  });
  svg.children.unshift(unrelated);
  primaryA.setAttribute('transform', 'translate(10,33) translate(101,70)');
  primaryB.setAttribute('transform', 'translate(6,36) translate(-20,170)');
  primaryA.appendChild(new FakeElement({
    attributes: { 'data-gbdraw-stable-feature-id': 'stable-feature-b' }
  }));
  primaryB.appendChild(new FakeElement({
    attributes: { 'data-gbdraw-stable-feature-id': 'stable-feature-a' }
  }));
  const plan = {
    records: [
      {
        recordKey: 'record-a',
        status: 'reference',
        anchor: { biologicalFeatureId: 'feature-a', stableFeatureSvgId: 'stable-feature-a' }
      },
      {
        recordKey: 'record-b',
        status: 'aligned',
        anchor: { biologicalFeatureId: 'feature-b', stableFeatureSvgId: 'stable-feature-b' }
      }
    ]
  };
  assert.deepEqual(
    materializeRecordTranslations(
      svg,
      [
        { recordKey: 'record-a', x: 0, y: 2 },
        { recordKey: 'record-b', x: 0, y: 5 }
      ],
      ['record-a', 'record-b'],
      plan,
      noDrawnIds
    ),
    [
      { recordKey: 'record-a', x: -20, y: 2 },
      { recordKey: 'record-b', x: 105, y: 2 }
    ]
  );

  primaryB.children = [];
  assert.throws(
    () => materializeRecordTranslations(
      svg,
      [
        { recordKey: 'record-a', x: 0, y: 2 },
        { recordKey: 'record-b', x: 0, y: 5 }
      ],
      ['record-a', 'record-b'],
      plan,
      noDrawnIds
    ),
    /cannot bind alignment record "record-a"/
  );

  // OV-3538: a record an older gbdraw drew reverse complemented draws its features under their hash in the drawn
  // record, not under the stable ID the plan's anchor names. The anchor's drawn feature ID, which the features Load
  // read again from the sources give (the resolver port), binds the record group instead.
  primaryB.appendChild(new FakeElement({
    attributes: { 'data-gbdraw-feature-id': 'drawn-a_record_1', 'data-gbdraw-stable-feature-id': 'drawn-a' }
  }));
  const drawnFeatureIdsOf = (anchor) => (anchor.biologicalFeatureId === 'feature-a' ? ['drawn-a_record_1'] : []);
  const base = [{ recordKey: 'record-a', x: 0, y: 2 }, { recordKey: 'record-b', x: 0, y: 5 }];
  assert.deepEqual(
    materializeRecordTranslations(svg, base, ['record-a', 'record-b'], plan, drawnFeatureIdsOf),
    [
      { recordKey: 'record-a', x: -20, y: 2 },
      { recordKey: 'record-b', x: 105, y: 2 }
    ]
  );
  // A drawn ID that names a feature of another record group binds no record twice.
  primaryA.appendChild(new FakeElement({ attributes: { 'data-gbdraw-feature-id': 'drawn-a_record_1' } }));
  assert.throws(
    () => materializeRecordTranslations(svg, base, ['record-a', 'record-b'], plan, drawnFeatureIdsOf),
    /binds one record group to multiple alignment records|duplicate record key "record-a"/
  );
}

{
  // OV-3538: one record drawn twice (a Session before 40 that loaded one GenBank file twice) draws the same stable
  // IDs in both record groups, so the anchors of both copies name both groups by their stable ID. The drawn IDs,
  // which name one drawn record each, bind each group to its own copy.
  const { svg, primaryA, primaryB } = schemaOneSvg();
  primaryA.setAttribute('transform', 'translate(10,33) translate(101,70)');
  primaryB.setAttribute('transform', 'translate(6,36) translate(-20,170)');
  primaryA.appendChild(new FakeElement({
    attributes: { 'data-gbdraw-feature-id': 'same_record_1', 'data-gbdraw-stable-feature-id': 'same' }
  }));
  primaryB.appendChild(new FakeElement({
    attributes: { 'data-gbdraw-feature-id': 'same_record_2', 'data-gbdraw-stable-feature-id': 'same' }
  }));
  const anchorOf = (recordKey) => ({ recordKey, biologicalFeatureId: 'same', stableFeatureSvgId: 'same' });
  const plan = { records: [
    { recordKey: 'record-a', status: 'reference', anchor: anchorOf('record-a') },
    { recordKey: 'record-b', status: 'aligned', anchor: anchorOf('record-b') }
  ] };
  const drawnIds = { 'record-a': ['same_record_1'], 'record-b': ['same_record_2'] };
  const base = [{ recordKey: 'record-a', x: 0, y: 2 }, { recordKey: 'record-b', x: 0, y: 5 }];
  assert.deepEqual(
    materializeRecordTranslations(svg, base, ['record-a', 'record-b'], plan, (anchor) => drawnIds[anchor.recordKey]),
    [
      { recordKey: 'record-a', x: 105, y: -1 },
      { recordKey: 'record-b', x: -20, y: 5 }
    ]
  );
  // Without the drawn IDs the stable ID names both groups, as before.
  assert.throws(
    () => materializeRecordTranslations(svg, base, ['record-a', 'record-b'], plan, noDrawnIds),
    /binds one record group to multiple alignment records/
  );
}

{
  const missing = new FakeElement({ tagName: 'svg' });
  assert.throws(
    () => parseCompositionMetadata(missing),
    (error) => error instanceof CompositionMetadataError && error.code === 'MISSING_COMPOSITION_METADATA'
  );
  missing.setAttribute(COMPOSITION_SCHEMA_ATTRIBUTE, '1');
  missing.setAttribute(COMPOSITION_METADATA_ATTRIBUTE, '{broken');
  assert.throws(() => parseCompositionMetadata(missing), /not valid JSON/);
}

{
  const { svg } = schemaOneSvg();
  const metadata = JSON.parse(svg.getAttribute(COMPOSITION_METADATA_ATTRIBUTE));
  delete metadata.legendReflow;
  svg.setAttribute(COMPOSITION_METADATA_ATTRIBUTE, JSON.stringify(metadata));
  assert.throws(
    () => parseCompositionMetadata(svg),
    /legendReflow is required when a legend is present/
  );
}

{
  const { svg } = schemaOneSvg();
  const metadata = JSON.parse(svg.getAttribute(COMPOSITION_METADATA_ATTRIBUTE));
  metadata.legend = null;
  metadata.legendReflow = legendReflow;
  metadata.legendSide = 'none';
  svg.setAttribute(COMPOSITION_METADATA_ATTRIBUTE, JSON.stringify(metadata));
  assert.throws(
    () => parseCompositionMetadata(svg),
    /legendReflow requires a legend target/
  );
}

// The Legend layout inputs Python writes into legendReflow: absent from SVGs
// written before them, all or none, and kept unchanged by a composition edit.
const pythonLayoutInputs = {
  fontFile: 'LiberationSans-Regular',
  fontSize: 14,
  primaryLocalBounds: { minX: 10.1, minY: 20, maxX: 110.30000000000001, maxY: 100 },
  wrapWidth: 100.20000000000002
};
/** @param {Record<string, unknown>} reflow */
const withLegendReflow = (reflow) => {
  const fixture = schemaOneSvg();
  const metadata = JSON.parse(fixture.svg.getAttribute(COMPOSITION_METADATA_ATTRIBUTE));
  metadata.legendReflow = reflow;
  fixture.svg.setAttribute(COMPOSITION_METADATA_ATTRIBUTE, JSON.stringify(metadata));
  return fixture;
};
/** @param {FakeElement} svg */
const editLegendSide = (svg) => applyCompositionEdit(svg, {
  legendSide: 'bottom',
  legendLocalBounds: { x: -2, y: -5, width: 80, height: 25 },
  titleLocalBounds: { x: -5, y: -10, width: 60, height: 20 }
});

{
  const { svg } = schemaOneSvg();
  assert.deepEqual(parseCompositionMetadata(svg).legendReflow, legendReflow);
  editLegendSide(svg);
  assert.deepEqual(
    JSON.parse(svg.getAttribute(COMPOSITION_METADATA_ATTRIBUTE)).legendReflow,
    legendReflow
  );
}

{
  const full = { ...legendReflow, ...pythonLayoutInputs };
  const { svg } = withLegendReflow(full);
  assert.deepEqual(parseCompositionMetadata(svg).legendReflow, full);
  editLegendSide(svg);
  assert.deepEqual(JSON.parse(svg.getAttribute(COMPOSITION_METADATA_ATTRIBUTE)).legendReflow, full);
  assert.equal(
    parseCompositionMetadata(withLegendReflow({ ...full, fontFile: null }).svg).legendReflow.fontFile,
    null
  );
}

// Results saved by v0.14.x still carry the unread `dpi`; it validates and is
// dropped, and the same Result without it validates too.
{
  const full = { ...legendReflow, ...pythonLayoutInputs };
  for (const stored of [{ ...full, dpi: 96 }, { ...full, dpi: 'ignored' }, full]) {
    assert.deepEqual(parseCompositionMetadata(withLegendReflow(stored).svg).legendReflow, full);
  }
}

// A replan docks against the primary box Python recorded (Z1), while it is
// still the primary's box: rebuilt from x and width, a max edge can differ
// by one ulp. A recorded box the primary no longer has is not used.
{
  const replan = (primaryLocalBounds) => replanCompositionMetadata(
    parseCompositionMetadata(withLegendReflow({ ...legendReflow, ...pythonLayoutInputs, primaryLocalBounds }).svg),
    { titleSide: 'none' }
  );
  const request = {
    legendBounds: { x: -2, y: -5, width: 30, height: 20 },
    legendSide: 'right',
    spacing: compositionSpacing,
    overlayPolicy
  };
  // The fixture's primary: final bounds (16, 56, 100, 80) less its automatic
  // translation (6, 36).
  const derived = planComposition({ ...request, primaryBounds: { x: 10, y: 20, width: 100, height: 80 } });
  const exact = { minX: 10, minY: 20, maxX: 110.00000000000001, maxY: 100.00000000000001 };
  const recorded = planComposition({ ...request, primaryBox: exact });
  assert.notDeepEqual(recorded, derived, 'the ulp reaches the plan');
  assert.deepEqual(replan(exact), recorded);
  assert.deepEqual(replan({ minX: 10, minY: 20, maxX: 111, maxY: 100 }), derived);
}

// A replan places the Legend among the obstacles Python planned with, recorded
// in the primary's frame (`overlayObstacleLocalBounds`, OV-4186): rebuilt from
// the final x and width less the translation, a max edge can differ by one
// ulp. A composition edit keeps the recorded boxes; there is one per obstacle.
{
  // The fixture's primary translation is (6, 36).
  const final = { x: 16.1, y: 56.3, width: 30.2, height: 20.7 };
  const exact = { minX: 10.1, minY: 20.3, maxX: 40.3, maxY: 41 };
  const withObstacles = (overlayObstacleLocalBounds) => {
    const fixture = schemaOneSvg();
    const metadata = JSON.parse(fixture.svg.getAttribute(COMPOSITION_METADATA_ATTRIBUTE));
    metadata.overlayObstacles = [final];
    if (overlayObstacleLocalBounds !== undefined) metadata.overlayObstacleLocalBounds = overlayObstacleLocalBounds;
    fixture.svg.setAttribute(COMPOSITION_METADATA_ATTRIBUTE, JSON.stringify(metadata));
    return fixture.svg;
  };
  const request = {
    primaryBounds: { x: 10, y: 20, width: 100, height: 80 },
    legendBounds: { x: -2, y: -5, width: 30, height: 20 },
    legendSide: 'upper_left',
    spacing: compositionSpacing,
    overlayPolicy
  };
  const options = { legendSide: 'upper_left', titleSide: 'none' };
  const recorded = planComposition({ ...request, overlayObstacleBoxes: [exact] });
  const derived = planComposition({
    ...request,
    overlayObstacles: [{ x: final.x - 6, y: final.y - 36, width: final.width, height: final.height }]
  });
  assert.notDeepEqual(recorded, derived, 'the ulp reaches the plan');
  assert.deepEqual(replanCompositionMetadata(parseCompositionMetadata(withObstacles([exact])), options), recorded);
  assert.deepEqual(replanCompositionMetadata(parseCompositionMetadata(withObstacles()), options), derived);

  const svg = withObstacles([exact]);
  applyCompositionEdit(svg, { legendSide: 'upper_left', titleSide: 'none' });
  const written = JSON.parse(svg.getAttribute(COMPOSITION_METADATA_ATTRIBUTE));
  assert.deepEqual(written.overlayObstacleLocalBounds, [{ maxX: 40.3, maxY: 41, minX: 10.1, minY: 20.3 }]);
  assert.deepEqual(written.overlayObstacles, recorded.overlayObstacles);

  for (const value of [[], [exact, exact], exact]) {
    assert.throws(
      () => parseCompositionMetadata(withObstacles(value)),
      /overlayObstacleLocalBounds must hold one box per overlay obstacle/
    );
  }
  assert.throws(
    () => parseCompositionMetadata(withObstacles([{ ...exact, maxX: 1 }])),
    /overlayObstacleLocalBounds\[0\] must not be inverted/
  );
}

// The planner refuses an overlay obstacle outside the primary, as Python's
// `CompositionRequest` does. An obstacle Python planned on the primary's edge
// and a Result rebuilt from the final x and width less the translation (here
// x 90.2 + width 9.700000000000003 = 99.9 on a primary of x 30.9, width 69,
// moved 0.1) can cross that edge by one ulp; the rebuilt box keeps Python's
// edge, so a v0.14 Result still replans.
{
  const request = {
    primaryBounds: { x: 10, y: 20, width: 100, height: 80 },
    legendBounds: { x: -2, y: -5, width: 30, height: 20 },
    legendSide: 'upper_left',
    spacing: compositionSpacing,
    overlayPolicy
  };
  for (const outside of [
    { x: 9, y: 30, width: 10, height: 10 },
    { x: 50, y: 30, width: 60.5, height: 10 },
    { x: 50, y: 19.5, width: 10, height: 10 },
    { x: 50, y: 95, width: 10, height: 5.5 }
  ]) {
    for (const legendSide of ['upper_left', 'right', 'none']) {
      assert.throws(
        () => planComposition({ ...request, legendSide, overlayObstacles: [outside] }),
        /Overlay obstacles must lie inside the primary item's bounds/
      );
    }
  }
  planComposition({ ...request, overlayObstacles: [{ x: 10, y: 20, width: 100, height: 80 }] });

  const fixture = schemaOneSvg();
  const metadata = JSON.parse(fixture.svg.getAttribute(COMPOSITION_METADATA_ATTRIBUTE));
  metadata.primary = targetPayload('primary', [0.1, 0], 'finalBounds', { x: 30.9, y: 56, width: 69, height: 80 });
  metadata.overlayObstacles = [{ x: 90.2, y: 56, width: 9.700000000000003, height: 20 }];
  fixture.svg.setAttribute(COMPOSITION_METADATA_ATTRIBUTE, JSON.stringify(metadata));
  const parsed = parseCompositionMetadata(fixture.svg);
  assert.ok((90.2 - 0.1) + 9.700000000000003 > (30.9 - 0.1) + 69, 'the rebuilt edge crosses the primary by an ulp');
  assert.deepEqual(
    replanCompositionMetadata(parsed, { legendSide: 'upper_right', titleSide: 'none' }),
    replanCompositionMetadata(
      { ...parsed, overlayObstacleLocalBounds: [{ minX: 90.2 - 0.1, minY: 56, maxX: (30.9 - 0.1) + 69, maxY: 76 }] },
      { legendSide: 'upper_right', titleSide: 'none' }
    )
  );
}

// A replan places the Legend and the title with the boxes Python placed them
// with (`legendLocalBounds`, `titleLocalBounds`, OV-4291): rebuilt from x and
// width, a max edge can differ by one ulp. A composition edit keeps them, a
// Legend edit writes the Legend layout's box, and a box needs its target.
{
  const legendBox = { minX: -1.7, minY: -5.3, maxX: 31.1, maxY: 14.7 };
  const titleBox = { minX: -2.3, minY: -5.3, maxX: 54.7, maxY: 9.9 };
  // The bounds Python wrote before it recorded the boxes: x, y, width, height.
  const boundsOf = (box) => ({ x: box.minX, y: box.minY, width: box.maxX - box.minX, height: box.maxY - box.minY });
  const legendBounds = boundsOf(legendBox);
  const titleBounds = boundsOf(titleBox);
  assert.notEqual(legendBounds.x + legendBounds.width, legendBox.maxX, 'x + width is not the max edge');
  assert.notEqual(titleBounds.y + titleBounds.height, titleBox.maxY, 'y + height is not the max edge');
  const withBoxes = (boxes) => {
    const fixture = schemaOneSvg();
    const metadata = JSON.parse(fixture.svg.getAttribute(COMPOSITION_METADATA_ATTRIBUTE));
    metadata.legend.localBounds = legendBounds;
    metadata.title.localBounds = titleBounds;
    Object.assign(metadata, boxes);
    fixture.svg.setAttribute(COMPOSITION_METADATA_ATTRIBUTE, JSON.stringify(metadata));
    return fixture.svg;
  };
  const request = {
    primaryBounds: { x: 10, y: 20, width: 100, height: 80 },
    legendSide: 'right',
    titleSide: 'top',
    spacing: compositionSpacing,
    overlayPolicy
  };
  const recorded = planComposition({ ...request, legendBox, titleBox });
  const derived = planComposition({ ...request, legendBounds, titleBounds });
  assert.notDeepEqual(recorded, derived, 'the ulp reaches the plan');
  const recordedSvg = withBoxes({ legendLocalBounds: legendBox, titleLocalBounds: titleBox });
  assert.deepEqual(replanCompositionMetadata(parseCompositionMetadata(recordedSvg)), recorded);
  assert.deepEqual(replanCompositionMetadata(parseCompositionMetadata(withBoxes({}))), derived);

  applyCompositionEdit(recordedSvg);
  const kept = JSON.parse(recordedSvg.getAttribute(COMPOSITION_METADATA_ATTRIBUTE));
  assert.deepEqual(kept.legendLocalBounds, { maxX: 31.1, maxY: 14.7, minX: -1.7, minY: -5.3 });
  assert.deepEqual(kept.titleLocalBounds, { maxX: 54.7, maxY: 9.9, minX: -2.3, minY: -5.3 });
  assert.deepEqual(kept.title.automaticTranslation, recorded.placements.title.automaticTranslation);

  const laidOut = { minX: 0.5, minY: 0.25, maxX: 40.75, maxY: 30.125 };
  applyCompositionEdit(recordedSvg, { legendSide: 'left', legendLocalBox: laidOut });
  const edited = JSON.parse(recordedSvg.getAttribute(COMPOSITION_METADATA_ATTRIBUTE));
  assert.deepEqual(edited.legendLocalBounds, { maxX: 40.75, maxY: 30.125, minX: 0.5, minY: 0.25 });
  assert.deepEqual(edited.legend.localBounds, { height: 29.875, width: 40.25, x: 0.5, y: 0.25 });

  applyCompositionEdit(recordedSvg, { legendLocalBounds: { x: 1, y: 2, width: 3, height: 4 } });
  assert.equal(Object.hasOwn(JSON.parse(recordedSvg.getAttribute(COMPOSITION_METADATA_ATTRIBUTE)), 'legendLocalBounds'), false,
    'bounds without a box drop the stale box');

  const noTitle = withBoxes({ titleLocalBounds: titleBox });
  const metadata = JSON.parse(noTitle.getAttribute(COMPOSITION_METADATA_ATTRIBUTE));
  metadata.title = null;
  noTitle.setAttribute(COMPOSITION_METADATA_ATTRIBUTE, JSON.stringify(metadata));
  assert.throws(() => parseCompositionMetadata(noTitle), /titleLocalBounds needs a composition.title target/);
  assert.throws(
    () => parseCompositionMetadata(withBoxes({ legendLocalBounds: { ...legendBox, maxX: -3 } })),
    /legendLocalBounds must not be inverted/
  );
}

// A Result written before Python recorded the obstacles' local boxes (here a
// v0.14 Session's stored Circular Result) replans with them rebuilt from the
// final bounds less the primary's translation.
{
  const session = JSON.parse(readFileSync(
    new URL('../fixtures/sessions/HmmtDNA_ATskew.v40-schema5.json', import.meta.url),
    'utf8'
  ));
  const content = String(session.results[0].content);
  const attribute = (name) => {
    const match = content.match(new RegExp(`${name}="([^"]*)"`));
    return match ? match[1].replaceAll('&quot;', '"').replaceAll('&lt;', '<').replaceAll('&gt;', '>').replaceAll('&amp;', '&') : null;
  };
  const svg = { getAttribute: attribute };
  const metadata = parseCompositionMetadata(svg);
  assert.ok(metadata.overlayObstacles.length > 0);
  assert.equal(metadata.overlayObstacleLocalBounds, null);
  assert.equal(metadata.legendLocalBounds, null);
  const [dx, dy] = metadata.primary.automaticTranslation;
  const rebuilt = metadata.overlayObstacles.map((bounds) => (
    { minX: bounds.x - dx, minY: bounds.y - dy, maxX: bounds.x - dx + bounds.width, maxY: bounds.y - dy + bounds.height }
  ));
  assert.deepEqual(
    replanCompositionMetadata(metadata),
    replanCompositionMetadata({ ...metadata, overlayObstacleLocalBounds: rebuilt })
  );
}

for (const field of Object.keys(pythonLayoutInputs)) {
  /** @type {Record<string, unknown>} */
  const partial = { ...legendReflow, ...pythonLayoutInputs };
  delete partial[field];
  assert.throws(
    () => parseCompositionMetadata(withLegendReflow(partial).svg),
    /incomplete set of Python layout inputs/,
    `legendReflow without ${field} was accepted`
  );
}

for (const [field, invalid, message] of [
  ['fontFile', '', /fontFile must be a non-empty string or null/],
  ['fontFile', 3, /fontFile must be a non-empty string or null/],
  ['fontSize', 0, /legendReflow\.fontSize must be positive/],
  ['fontSize', '14', /legendReflow\.fontSize must be a finite number/],
  ['wrapWidth', -1, /legendReflow\.wrapWidth must be non-negative/],
  ['wrapWidth', null, /legendReflow\.wrapWidth must be a finite number/],
  ['primaryLocalBounds', null, /primaryLocalBounds must be an object/],
  ['primaryLocalBounds', { minX: 0, minY: 0, maxX: 1 }, /primaryLocalBounds\.maxY must be a finite number/],
  ['primaryLocalBounds', { minX: 5, minY: 0, maxX: 1, maxY: 1 }, /primaryLocalBounds must not be inverted/]
]) {
  const reflow = { ...legendReflow, ...pythonLayoutInputs, [String(field)]: invalid };
  assert.throws(
    () => parseCompositionMetadata(withLegendReflow(reflow).svg),
    message,
    `legendReflow.${field} accepted ${JSON.stringify(invalid)}`
  );
}

{
  const numericFields = [];
  for (const [role, boundsKey] of [
    ['primary', 'finalBounds'],
    ['legend', 'localBounds'],
    ['title', 'localBounds']
  ]) {
    for (const index of [0, 1]) {
      numericFields.push({
        path: `composition.${role}.automaticTranslation[${index}]`,
        set: (metadata, value) => { metadata[role].automaticTranslation[index] = value; }
      });
    }
    for (const field of ['x', 'y', 'width', 'height']) {
      numericFields.push({
        path: `composition.${role}.${boundsKey}.${field}`,
        set: (metadata, value) => { metadata[role][boundsKey][field] = value; }
      });
    }
  }
  for (const field of ['x', 'y', 'width', 'height']) {
    numericFields.push({
      path: `composition.overlayObstacles[0].${field}`,
      set: (metadata, value) => {
        metadata.overlayObstacles = [{ x: 0, y: 0, width: 10, height: 10 }];
        metadata.overlayObstacles[0][field] = value;
      }
    });
  }
  for (const field of [
    'dockGapPx',
    'edgePaddingPx',
    'overlayClearancePx',
    'stackGapPx',
    'titleGapPx'
  ]) {
    numericFields.push({
      path: `composition.spacing.${field}`,
      set: (metadata, value) => { metadata.spacing[field] = value; }
    });
  }
  for (const field of ['colorRectSize', 'lineHeight', 'textXOffset']) {
    numericFields.push({
      path: `composition.legendReflow.${field}`,
      set: (metadata, value) => { metadata.legendReflow[field] = value; }
    });
  }
  numericFields.push({
    path: 'composition.overlayPolicy.quadrantBoundaryRatio',
    set: (metadata, value) => { metadata.overlayPolicy.quadrantBoundaryRatio = value; }
  });

  const invalidWireNumbers = [
    null,
    true,
    false,
    '12',
    '',
    [],
    {},
    undefined,
    Number.NaN,
    Number.POSITIVE_INFINITY,
    Number.NEGATIVE_INFINITY
  ];
  for (const numericField of numericFields) {
    for (const invalid of invalidWireNumbers) {
      const { svg } = schemaOneSvg();
      const metadata = JSON.parse(svg.getAttribute(COMPOSITION_METADATA_ATTRIBUTE));
      numericField.set(metadata, invalid);
      svg.setAttribute(COMPOSITION_METADATA_ATTRIBUTE, JSON.stringify(metadata));
      assert.throws(
        () => parseCompositionMetadata(svg),
        (error) => (
          error instanceof CompositionMetadataError &&
          (
            error.message.includes(numericField.path) ||
            (
              invalid === undefined &&
              numericField.path.startsWith('composition.overlayPolicy.') &&
              error.message.includes('overlayPolicy has an invalid field set')
            )
          )
        ),
        `${numericField.path} accepted ${String(invalid)}`
      );
    }
  }
}

{
  const { svg } = schemaOneSvg();
  const metadata = JSON.parse(svg.getAttribute(COMPOSITION_METADATA_ATTRIBUTE));
  delete metadata.overlayPolicy;
  svg.setAttribute(COMPOSITION_METADATA_ATTRIBUTE, JSON.stringify(metadata));
  assert.throws(() => parseCompositionMetadata(svg), /overlayPolicy must be an object/);

  for (const [field, invalid] of [
    ['candidateScoreOrder', ['nearEdgeX']],
    ['canvasGrowthCandidateOrder', ['horizontal', 'horizontal']],
    ['canvasGrowthScoreOrder', ['addedArea', 'addedExtent', true]],
    ['quadrantBoundaryRatio', '0.5']
  ]) {
    const next = schemaOneSvg();
    const payload = JSON.parse(next.svg.getAttribute(COMPOSITION_METADATA_ATTRIBUTE));
    payload.overlayPolicy[field] = invalid;
    next.svg.setAttribute(COMPOSITION_METADATA_ATTRIBUTE, JSON.stringify(payload));
    assert.throws(
      () => parseCompositionMetadata(next.svg),
      new RegExp(`overlayPolicy\\.${field}`)
    );
  }
}

{
  const legacy = new FakeElement({ tagName: 'svg', attributes: { viewBox: '0 0 200 100' } });
  const primary = new FakeElement({
    id: 'record',
    attributes: { transform: 'translate(10,20) scale(2)' },
    bbox: { x: 0, y: 0, width: 40, height: 20 }
  });
  const legend = new FakeElement({
    id: 'legend',
    attributes: { transform: 'translate(100,5) rotate(3)' },
    bbox: { x: 0, y: 0, width: 30, height: 15 }
  });
  legacy.appendChild(primary);
  legacy.appendChild(legend);
  const binding = normalizeLegacyComposition(legacy, { legendSide: 'right', titleSide: 'none' });
  assert.equal(binding.metadata.legacyNormalized, true);
  assert.equal(primary.getAttribute('transform'), 'translate(0,0) translate(10,20) scale(2)');
  assert.equal(legend.getAttribute('transform'), 'translate(0,0) translate(100,5) rotate(3)');
  assert.deepEqual(compositionUserDeltas(legacy), {
    primary: [[0, 0]],
    legend: [0, 0],
    title: null
  });
}

{
  const legacy = new FakeElement({
    tagName: 'svg',
    attributes: {
      viewBox: '0 0 200 120',
      'data-horizontal-viewbox': '0 0 200 120',
      'data-vertical-viewbox': '0 0 160 100'
    }
  });
  const primary = new FakeElement({
    id: 'record',
    attributes: { transform: 'translate(10,20)' }
  });
  const legend = new FakeElement({
    id: 'legend',
    attributes: { transform: 'translate(75,92)' }
  });
  const title = new FakeElement({
    id: 'plot_title',
    attributes: { transform: 'translate(100,86)' }
  });
  primary.getBBox = legend.getBBox = title.getBBox = () => {
    throw new Error('Detached legacy admission must not call getBBox().');
  };
  legacy.appendChild(primary);
  legacy.appendChild(legend);
  legacy.appendChild(title);
  const binding = normalizeLegacyComposition(legacy, {
    legendSide: 'bottom',
    titleSide: 'bottom',
    userDeltas: { legend: [5, 2] }
  });
  assert.deepEqual(binding.metadata.primary.finalBounds, {
    x: 0, y: 0, width: 200, height: 100
  });
  assert.deepEqual(binding.metadata.legend.localBounds, {
    x: 70, y: 90, width: 60, height: 20
  });
  assert.deepEqual(binding.metadata.title.localBounds, {
    x: 0, y: 76, width: 200, height: 20
  });
}

{
  const legacy = new FakeElement({ tagName: 'svg', attributes: { viewBox: '0 0 200 100' } });
  const primary = new FakeElement({
    id: 'record',
    attributes: { transform: 'translate(10,20) scale(2)' },
    bbox: { x: 0, y: 0, width: 40, height: 20 }
  });
  const legend = new FakeElement({
    id: 'legend',
    attributes: { transform: 'translate(100,5) rotate(3)' },
    bbox: { x: 0, y: 0, width: 30, height: 15 }
  });
  const lengthBar = new FakeElement({
    id: 'length_bar',
    attributes: { transform: 'translate(30,40) scale(1)' },
    bbox: { x: 0, y: 0, width: 25, height: 5 }
  });
  legacy.appendChild(primary);
  legacy.appendChild(lengthBar);
  legacy.appendChild(legend);
  normalizeLegacyComposition(legacy, {
    legendSide: 'right',
    userDeltas: { primary: [3, -4], lengthBar: [9, 1], legend: [5, 2] }
  });
  assert.equal(primary.getAttribute('transform'), 'translate(3,-4) translate(7,24) scale(2)');
  assert.equal(lengthBar.getAttribute('transform'), 'translate(9,1) translate(21,39) scale(1)');
  assert.equal(legend.getAttribute('transform'), 'translate(5,2) translate(95,3) rotate(3)');
  assert.deepEqual(compositionUserDeltas(legacy), {
    primary: [[3, -4], [9, 1]],
    legend: [5, 2],
    title: null
  });
  resetCompositionUserDeltas(legacy);
  assert.equal(primary.getAttribute('transform'), 'translate(0,0) translate(7,24) scale(2)');
  assert.equal(lengthBar.getAttribute('transform'), 'translate(0,0) translate(21,39) scale(1)');
  assert.equal(legend.getAttribute('transform'), 'translate(0,0) translate(95,3) rotate(3)');
}

console.log('composition layout tests passed');


// S01: Result-owned decoration continuity, independent of primary/result order.
const { projectCompositionRecordIdentity } = await import('../../gbdraw/web/js/services/session-request.js');
const { normalizeUserFacingError } = await import('../../gbdraw/web/js/utils/error-normalization.js');
const { captureDecorationContinuity } = await import('../../gbdraw/web/js/app/legend-layout/decoration-continuity.js');
const continuityCanonical = (keys = ['a'], grouping = 'single') => ({
  renderRequest: { mode: 'linear', grouping, records: keys.map(recordKey => ({
    recordKey, cardinality: 'exactly_one', selector: { kind: 'recordIndex', index: 0 }, windows: [],
    source: { kind: 'genbank', resourceId: `source-${recordKey}` }
  })) },
  resources: Object.fromEntries(keys.map(key => [`source-${key}`, { encoding: 'base64', data: 'YWJj', size: 3 }]))
});
const continuityCatalog = keys => ({ items: keys.map(recordKey => ({ recordKeys: [recordKey] })) });
const decorationSvg = (delta = [40, 20]) => {
  const fixture = schemaOneSvg();
  fixture.primaryB.setAttribute('id', 'length_bar');
  resetCompositionUserDeltas(fixture.svg);
  applyCompositionUserDeltas(fixture.svg, { legend: delta, title: delta, primary: [[9, 7], delta] });
  return fixture;
};
const captureFixture = (fixture, canonical = continuityCanonical(), keys = ['a']) => captureDecorationContinuity({ projectRecordIdentity: projectCompositionRecordIdentity,
  canonical, catalog: continuityCatalog(keys), results: [{ content: '' }], mountedSvg: fixture.svg
});
{
  const old = decorationSvg();
  const canonical = continuityCanonical();
  const snapshot = captureFixture(old, canonical);
  // Mutating the old preview after capture must not change the in-flight delta.
  applyCompositionUserDeltas(old.svg, { legend: [99, 88] });
  const candidate = decorationSvg([0, 0]);
  candidate.svg.children.reverse();
  const metadata = parseCompositionMetadata(candidate.svg);
  metadata.legend.automaticTranslation = [300, 400];
  candidate.svg.setAttribute(COMPOSITION_METADATA_ATTRIBUTE, JSON.stringify(metadata));
  const transforms = snapshot(canonical, { catalog: continuityCatalog(['a']) });
  transforms[0](candidate.svg);
  transforms[0](candidate.svg); // idempotence at the same candidate seam
  const actual = compositionUserDeltas(candidate.svg);
  assert.deepEqual(actual.legend, [40, 20]);
  assert.deepEqual(actual.title, [40, 20]);
  assert.deepEqual(actual.primary, [[40, 20], [9, 7]]); // reversed primary; record unchanged
  assert.equal(readLeadingTranslate(candidate.legend.getAttribute('transform')).x, 340);
  const second = captureFixture(candidate, canonical)(canonical, { catalog: continuityCatalog(['a']) });
  const regenerated = decorationSvg([0, 0]);
  second[0](regenerated.svg);
  assert.deepEqual(compositionUserDeltas(regenerated.svg).legend, [40, 20]);
}
{
  const zero = decorationSvg([0, 0]);
  assert.equal(captureFixture(zero), null); // record-only offset is excluded
  assert.equal(captureDecorationContinuity(), null);
  const snapshot = captureFixture(decorationSvg());
  for (const mutate of [
    c => { c.resources['source-a'].data = 'ZGVm'; },
    c => { c.renderRequest.records[0].windows = [{ start: 1, end: 10, reverseComplement: false, column: null }]; },
    c => { c.renderRequest.mode = 'circular'; },
    c => { c.renderRequest.grouping = 'grid'; },
    c => { c.renderRequest.records[0].recordKey = 'changed'; },
    c => { delete c.resources['source-a']; }
  ]) {
    const candidate = continuityCanonical(); mutate(candidate);
    assert.throws(() => snapshot(candidate, { catalog: continuityCatalog(['a']) }), { code: 'DECORATION_CONTINUITY', context: { field: 'decorations', inputOrdinal: 1, reason: 'DECORATION_IDENTITY' } });
  }
  assert.throws(() => captureFixture(decorationSvg(), null)(continuityCanonical(), { catalog: continuityCatalog(['a']) }), { code: 'DECORATION_CONTINUITY', context: { field: 'decorations', inputOrdinal: 1, reason: 'DECORATION_IDENTITY' } });
  const missing = decorationSvg([0, 0]);
  const metadata = parseCompositionMetadata(missing.svg);
  metadata.title = null; metadata.titleSide = 'none';
  missing.svg.setAttribute(COMPOSITION_METADATA_ATTRIBUTE, JSON.stringify(metadata));
  missing.svg.children = missing.svg.children.filter(child => child !== missing.title);
  assert.throws(() => snapshot(continuityCanonical(), { catalog: continuityCatalog(['a']) })[0](missing.svg),
    { code: 'DECORATION_CONTINUITY', context: { field: 'title', inputOrdinal: 1, reason: 'DECORATION_TARGET' } });
  const invalid = decorationSvg(); invalid.legend.setAttribute('transform', 'translate(NaN,20)');
  assert.throws(() => captureFixture(invalid), { code: 'DECORATION_CONTINUITY' });
}
{
  const a = decorationSvg([40, 20]), b = decorationSvg([-15, 5]);
  const canonical = continuityCanonical(['a', 'b'], 'batch');
  let parses = 0;
  class Parser { parseFromString(content) { parses++; return { documentElement: content === 'b' ? b.svg : a.svg }; } }
  const snapshot = captureDecorationContinuity({ projectRecordIdentity: projectCompositionRecordIdentity, canonical, catalog: continuityCatalog(['a', 'b']),
    results: [{ name: 'old-a', content: 'a' }, { name: 'old-b', content: 'b' }],
    mountedSvg: a.svg, selectedResultIndex: 0, parser: Parser });
  assert.equal(parses, 1);
  const transforms = snapshot(continuityCanonical(['b', 'a'], 'batch'), { catalog: continuityCatalog(['b', 'a']) });
  const nextA = decorationSvg([0, 0]), nextB = decorationSvg([0, 0]);
  transforms[0](nextB.svg); transforms[1](nextA.svg);
  assert.deepEqual(compositionUserDeltas(nextA.svg).legend, [40, 20]);
  assert.deepEqual(compositionUserDeltas(nextB.svg).legend, [-15, 5]);
  assert.throws(() => snapshot(canonical, { catalog: continuityCatalog(['a', 'a']) }),
    { code: 'DECORATION_CONTINUITY', context: { field: 'decorations', inputOrdinal: 1, reason: 'DECORATION_IDENTITY' } });
  // A zero-offset duplicate old output must still make correspondence ambiguous.
  const zero = decorationSvg([0, 0]);
  class DuplicateParser { parseFromString() { return { documentElement: zero.svg }; } }
  const duplicate = captureDecorationContinuity({ projectRecordIdentity: projectCompositionRecordIdentity, canonical: continuityCanonical(), catalog: continuityCatalog(['a', 'a']),
    results: [{content:''}, {content:''}], mountedSvg: a.svg, parser: DuplicateParser });
  assert.throws(() => duplicate(continuityCanonical(), { catalog: continuityCatalog(['a']) }),
    { code: 'DECORATION_CONTINUITY', context: { field: 'decorations', inputOrdinal: 1, reason: 'DECORATION_IDENTITY' } });
}
// OV-3632: a moved decoration stays with its record when Generate names the record of a file of one record in the
// CLI's form (an `exactly_one` record without a selector) where the committed request (a Session saved before) named
// it; another record of the source still has another identity.
{
  const named = (value, windows = []) => {
    const canonical = continuityCanonical();
    Object.assign(canonical.renderRequest.records[0], { selector: { kind: 'recordId', value }, windows });
    return canonical;
  };
  const cliForm = (windows = []) => {
    const canonical = continuityCanonical();
    Object.assign(canonical.renderRequest.records[0], { selector: null, windows });
    return canonical;
  };
  const window = [{ start: 1, end: 2, reverseComplement: false, column: null }];
  for (const windows of [[], window]) {
    const transforms = captureFixture(decorationSvg(), named('recone.1', windows))(cliForm(windows), { catalog: continuityCatalog(['a']) });
    const next = decorationSvg([0, 0]);
    transforms[0](next.svg);
    assert.deepEqual(compositionUserDeltas(next.svg).legend, [40, 20]);
  }
  assert.throws(() => captureFixture(decorationSvg(), named('recone.1'))(named('rectwo.1'), { catalog: continuityCatalog(['a']) }),
    { code: 'DECORATION_CONTINUITY', context: { field: 'decorations', inputOrdinal: 1, reason: 'DECORATION_IDENTITY' } });
}

{
  const diagnostic = normalizeUserFacingError({ code: 'DECORATION_CONTINUITY', stage: 'result-admission',
    message: 'PRIVATE GENOME', context: { field: 'scale', reason: 'DECORATION_TARGET', inputOrdinal: 2, raw: 'PRIVATE GENOME' } });
  assert.match(diagnostic.summary, /Reset Layout.*Result 2.*Field: Show Coordinate Scale.*missing/);
  assert.doesNotMatch(JSON.stringify(diagnostic), /PRIVATE GENOME/);
}

{
  const canonical = continuityCanonical(['collection']);
  canonical.renderRequest.records[0].cardinality = 'all';
  canonical.renderRequest.records[0].selector = null;
  canonical.renderRequest.records[0].windows = [{start: 10, end: 20, reverseComplement: false, column: null}];
  const snapshot = captureFixture(decorationSvg(), canonical, ['collection:1']);
  const candidate = structuredClone(canonical);
  canonical.renderRequest.records[0].windows[0].start = 11;
  const next = decorationSvg([0, 0]);
  snapshot(candidate, {catalog: continuityCatalog(['collection:1'])})[0](next.svg);
  assert.deepEqual(compositionUserDeltas(next.svg).legend, [40,20]);
  assert.throws(() => snapshot(canonical, {catalog: continuityCatalog(['collection:1'])}),
    { code: 'DECORATION_CONTINUITY', context: { field: 'decorations', inputOrdinal: 1, reason: 'DECORATION_IDENTITY' } });
  const huge = captureFixture(decorationSvg([1e308, 1e308]));
  const overflow = decorationSvg([0,0]);
  const metadata = parseCompositionMetadata(overflow.svg);
  metadata.legend.automaticTranslation = [1e308,1e308];
  overflow.svg.setAttribute(COMPOSITION_METADATA_ATTRIBUTE, JSON.stringify(metadata));
  assert.throws(() => huge(continuityCanonical(), {catalog: continuityCatalog(['a'])})[0](overflow.svg),
    { code: 'DECORATION_CONTINUITY', context: { field: 'legend', inputOrdinal: 1, reason: 'FINITE' } });
}

{
  const old = decorationSvg();
  const snapshot = captureFixture(old);
  const missingMetadata = decorationSvg([0,0]);
  missingMetadata.svg.removeAttribute(COMPOSITION_METADATA_ATTRIBUTE);
  try {
    snapshot(continuityCanonical(), {catalog:continuityCatalog(['a'])})[0](missingMetadata.svg);
    assert.fail('missing candidate metadata must reject');
  } catch (error) { assert.equal(error.code, 'DECORATION_CONTINUITY'); }
  const sourceFile = { size: 3, arrayBuffer() { throw new Error('extra genome read'); } };
  const canonical = continuityCanonical();
  const { setResourcePayloadOwner } = await import('../../gbdraw/web/js/services/resource-payload-owner.js');
  canonical.resources['source-a'] = setResourcePayloadOwner({size:3,encoding:'base64'},sourceFile);
  const filesSnapshot = captureFixture(old, canonical);
  const same = continuityCanonical();
  same.resources['source-a'] = setResourcePayloadOwner({size:3,encoding:'base64'},sourceFile);
  filesSnapshot(same, {catalog:continuityCatalog(['a'])})[0](decorationSvg([0,0]).svg);
  same.resources['source-a'] = setResourcePayloadOwner({size:3,encoding:'base64'}, {...sourceFile});
  assert.throws(() => filesSnapshot(same, {catalog:continuityCatalog(['a'])}),
    { code: 'DECORATION_CONTINUITY', context: { field: 'decorations', inputOrdinal: 1, reason: 'DECORATION_IDENTITY' } });
}

{
  const old = continuityCanonical();
  old.renderRequest.records[0].selector = null;
  const snapshot = captureFixture(decorationSvg(), old);
  const next = decorationSvg([0,0]);
  snapshot(continuityCanonical(), {catalog:continuityCatalog(['a'])})[0](next.svg);
  assert.deepEqual(compositionUserDeltas(next.svg).legend, [40,20]);
}

// Issue #1427: a Legend edit of a figure drawn to a requested size keeps the requested canvas while the content fits
// (centred), on every later edit as well; content larger than the box grows the canvas as at Auto.
{
  const { svg, metadata } = schemaOneSvg();
  svg.setAttribute(COMPOSITION_METADATA_ATTRIBUTE, JSON.stringify({ ...metadata, requestedCanvas: { widthPx: 400, heightPx: null } }));
  svg.setAttribute('viewBox', '0 0 400 132');
  svg.setAttribute('width', '400px');
  const renamed = { x: -2, y: -5, width: 50, height: 20 };
  const first = applyCompositionEdit(svg, { legendLocalBounds: renamed });
  assert.deepEqual(first.metadata.requestedCanvas, { widthPx: 400, heightPx: null });
  assert.equal(svg.getAttribute('viewBox').split(' ')[2], '400');
  const second = applyCompositionEdit(svg, { legendLocalBounds: { ...renamed, width: 60 } });
  assert.equal(svg.getAttribute('viewBox').split(' ')[2], '400');
  assert.equal(svg.getAttribute('width'), '400px');
  const auto = replanCompositionMetadata({ ...second.metadata, requestedCanvas: null });
  const sized = replanCompositionMetadata(second.metadata);
  assert.equal(sized.width, 400);
  assert.equal(sized.placements.primary.finalBounds.x - auto.placements.primary.finalBounds.x, (400 - auto.width) / 2,
    'the content is centred in the requested width');
  applyCompositionEdit(svg, { legendLocalBounds: { ...renamed, width: 400 } });
  assert.ok(Number(svg.getAttribute('viewBox').split(' ')[2]) > 400, 'content wider than the box grows the canvas');
  assert.equal(bindCompositionMetadata(svg).metadata.requestedCanvas?.widthPx, 400);
}
