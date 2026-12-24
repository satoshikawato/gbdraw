import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';

import {
  COMPOSITION_METADATA_ATTRIBUTE,
  COMPOSITION_SCHEMA_ATTRIBUTE,
  parseCompositionMetadata,
  replanCompositionMetadata
} from '../../gbdraw/web/js/app/legend-layout/composition-actions.js';

const repoRoot = fileURLToPath(new URL('../../', import.meta.url));
const oracle = spawnSync(
  process.env.PYTHON || 'python',
  ['tests/web/composition-python-oracle.py'],
  { cwd: repoRoot, encoding: 'utf8' }
);
assert.equal(
  oracle.status,
  0,
  `Python composition oracle failed:\n${oracle.stderr || oracle.stdout}`
);
const cases = JSON.parse(oracle.stdout);

const assertEquivalent = (actual, expected, path = 'plan') => {
  if (typeof expected === 'number') {
    assert.equal(typeof actual, 'number', `${path} is not numeric`);
    // The replan is Python's planner in Python's order of operations
    // (services/legend-layout.js), so the numbers are equal, not close.
    assert.ok(actual === expected, `${path}: expected ${expected}, received ${actual}`);
    return;
  }
  if (Array.isArray(expected)) {
    assert.ok(Array.isArray(actual), `${path} is not an array`);
    assert.equal(actual.length, expected.length, `${path} length differs`);
    expected.forEach((value, index) => assertEquivalent(actual[index], value, `${path}[${index}]`));
    return;
  }
  if (expected && typeof expected === 'object') {
    assert.deepEqual(Object.keys(actual).sort(), Object.keys(expected).sort(), `${path} keys differ`);
    Object.entries(expected).forEach(([key, value]) => {
      assertEquivalent(actual[key], value, `${path}.${key}`);
    });
    return;
  }
  assert.equal(actual, expected, `${path} differs`);
};

for (const parityCase of cases) {
  const attributes = new Map([
    [COMPOSITION_SCHEMA_ATTRIBUTE, parityCase.schema],
    [COMPOSITION_METADATA_ATTRIBUTE, JSON.stringify(parityCase.metadata)]
  ]);
  const svg = {
    getAttribute: (name) => attributes.has(name) ? attributes.get(name) : null
  };
  const metadata = parseCompositionMetadata(svg);
  const replayed = replanCompositionMetadata(metadata);
  assertEquivalent(replayed, parityCase.expected, parityCase.name);
  assert.equal(Object.hasOwn(parityCase.metadata, 'requestedCanvas'), parityCase.name === 'requested_canvas',
    `${parityCase.name}: requestedCanvas only for a requested size`);
}

assert.deepEqual(
  cases.map((parityCase) => parityCase.name),
  [
    'dock', 'overlay', 'title_stack', 'no_legend', 'canvas_growth',
    // Corner Legends that keep their corner's height (PD-OI-2224, OV-4183, OV-4445).
    'canvas_growth_partial', 'canvas_growth_fractional_edge', 'shifted_rounding_edge',
    'canvas_growth_title', 'canvas_growth_oversize', 'requested_canvas',
    // Corner Legends among obstacles with non-integer edges (OV-4186).
    'shifted_obstacle_edge',
    ...Array.from({ length: 40 }, (_, index) => `obstacle_edges_${index}`),
    // Legends and titles whose own boxes start at non-integer edges (OV-4291).
    'shifted_legend_edge',
    ...Array.from({ length: 40 }, (_, index) => `local_edges_${index}`)
  ]
);

console.log('Python and JavaScript composition runtime parity tests passed');
