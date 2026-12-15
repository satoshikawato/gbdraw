// P17 follow-up guard: dev-staging-only functional specs find Features drawer rows by the row's
// location text (a `data-cut-text` span, shown whole by app/field-hint.js when cut; it was the
// row's `title` until OV-4016), which the template binds to formatFeatureLocation(feat). PR CI does
// not run those specs, so when #656 changed the title to the 1-based location, the stale raw
// `start..end` locators failed only on dev staging. This PR-stage guard pins both sides of that
// contract: the template binding, and that every spec builds its row locator from the same formatter.
import assert from 'node:assert/strict';
import { readdirSync, readFileSync } from 'node:fs';
import test from 'node:test';

const REPO_ROOT = new URL('../../', import.meta.url);
const TEMPLATE = new URL('gbdraw/web/index.html', REPO_ROOT);
const SPEC_ROOT = new URL('tests/web/', REPO_ROOT);
const ROW_TITLE = 'data-cut-text>{{ formatFeatureLocation(feat) }}</span>';
const FORMATTER_IMPORT = "import('/gbdraw/web/js/services/feature-utils.js')";
const ROW_LOCATOR = /span\[data-cut-text\]:text-is\(/;
// A row location built from raw feature coordinates, e.g. span[data-cut-text]:text-is("${t.start}..${t.end}").
const RAW_COORDINATE_LOCATOR = /:text-is\("\$\{[^}]*\bstart\}\.\.\$\{[^}]*\bend\}/;

const listSpecs = (dir) => readdirSync(dir, { withFileTypes: true }).flatMap((entry) => {
  const url = new URL(entry.isDirectory() ? `${entry.name}/` : entry.name, dir);
  if (entry.isDirectory()) return entry.name === 'node_modules' ? [] : listSpecs(url);
  return entry.name.endsWith('.playwright.spec.js') ? [url] : [];
});

const rowLocatorSpecs = () => listSpecs(SPEC_ROOT)
  .map((url) => ({ path: url.pathname.slice(REPO_ROOT.pathname.length), source: readFileSync(url, 'utf8') }))
  .filter(({ source }) => ROW_LOCATOR.test(source));

export const rowLocatorViolations = (source) => {
  const violations = [];
  if (RAW_COORDINATE_LOCATOR.test(source)) violations.push('builds the row location from raw start..end');
  if (!source.includes(FORMATTER_IMPORT) || !source.includes('formatFeatureLocation(')) {
    violations.push('does not derive the row location from formatFeatureLocation');
  }
  return violations;
};

test('the Features drawer row location text is the shared location formatter', () => {
  const specs = rowLocatorSpecs().map(({ path }) => path);
  assert.ok(
    readFileSync(TEMPLATE, 'utf8').includes(ROW_TITLE),
    'The Features drawer row location binding in gbdraw/web/index.html changed. PR CI does not run '
      + `these specs, which find rows by that text: ${specs.join(', ')}. Update their locators, `
      + 'run them locally, and then update this guard.'
  );
});

test('specs that find Features drawer rows by location use formatFeatureLocation', () => {
  const specs = rowLocatorSpecs();
  assert.ok(specs.length > 0, 'no spec finds Features drawer rows by location; retire this guard');
  const failures = specs
    .map(({ path, source }) => ({ path, violations: rowLocatorViolations(source) }))
    .filter(({ violations }) => violations.length > 0);
  assert.deepEqual(failures, []);
});

test('the locator check rejects a raw-coordinate row location', () => {
  const raw = 'drawer.locator(`span[data-cut-text]:text-is("${target.start}..${target.end}")`)';
  assert.deepEqual(rowLocatorViolations(raw), [
    'builds the row location from raw start..end',
    'does not derive the row location from formatFeatureLocation'
  ]);
  const current = [
    "const { formatFeatureLocation } = await import('/gbdraw/web/js/services/feature-utils.js');",
    'const location = formatFeatureLocation(feature);',
    'drawer.locator(`span[data-cut-text]:text-is("${target.location}")`)'
  ].join('\n');
  assert.deepEqual(rowLocatorViolations(current), []);
});
