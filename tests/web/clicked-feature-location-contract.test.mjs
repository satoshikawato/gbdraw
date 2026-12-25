import assert from 'node:assert/strict';
import fs from 'node:fs';
import test from 'node:test';

const read = (path) => fs.readFileSync(new URL(`../../gbdraw/web/js/${path}`, import.meta.url), 'utf8');

test('clickedFeatureSummary shows only the location the popup payload carries', () => {
  const source = read('app/result-actions.js');
  const start = source.indexOf('const clickedFeatureSummary = computed(');
  assert.notEqual(start, -1);
  const body = source.slice(start, source.indexOf('\n\n', start));
  assert.match(body, /const cf = clickedFeature\.value;/);
  assert.match(body, /cf\?\.location \|\| ''/);
  // No envelope fallback that rebuilds start+1..end from cf.feat.
  assert.doesNotMatch(body, /\.feat\b|\.start\b|\.end\b|\.strand\b|\+ 1/);
});

test('every clickedFeature payload writer sets location with the shared formatter', () => {
  // The SVG owner opens the popup with the payload services/feature-popup.js builds.
  const actions = read('app/feature-editor/svg-actions.js');
  const opener = actions.slice(
    actions.indexOf('const buildClickedFeaturePayload ='),
    actions.indexOf('clickedFeature.value = buildClickedFeaturePayload(')
  );
  assert.match(opener, /return buildFeaturePopup\(feat, \{/);
  const popup = read('services/feature-popup.js');
  const builder = popup.slice(popup.indexOf('export const buildFeaturePopup ='));
  assert.match(builder, /const locationText = formatFeatureLocation\(feat\);/);
  assert.match(builder, /\blocation: locationText,/);
  // The popup payload is assigned from the builder only: no other production
  // module writes a non-null object to clickedFeature.value.
  const writers = [];
  for (const path of [
    'app/app-setup.js', 'app/feature-editor/color-actions.js', 'app/feature-editor/label-actions.js',
    'app/feature-editor/svg-actions.js', 'app/feature-editor/visibility-actions.js',
    'app/feature-search/preview-actions.js', 'app/feature-selection.js', 'app/orthogroups.js',
    'app/ui.js', 'app/watchers.js', 'services/reset.js', 'services/history-snapshot.js'
  ]) {
    for (const match of read(path).matchAll(/clickedFeature\.value = ([^;]+);/g)) {
      if (match[1].trim() !== 'null') writers.push(`${path}: ${match[1].trim()}`);
    }
  }
  assert.deepEqual(writers, ['app/feature-editor/svg-actions.js: buildClickedFeaturePayload(drawing, target, featureElements, renderedSvgId)']);
});

// Review r1 finding 2: the feature popup's Copy writes each detail row as one line of the UI language, the label and
// the value two values of one key ('{label}: {value}'), so Japanese gets its full-width colon and no line glues a
// translated label to an English ': '.
test('the feature popup Copy writes each detail row as the UI language writes a label and its value', async () => {
  globalThis.window = {
    Vue: { ref: (value) => ({ value }), reactive: (value) => value, computed: (getter) => ({ get value() { return getter(); } }) }
  };
  const { SOURCE_LOCALE, setUiLocale } = await import('../../gbdraw/web/js/utils/i18n.js');
  const { createClickedFeatureCopy } = await import('../../gbdraw/web/js/app/result-actions.js');
  /** @type {string[]} */
  const copied = [];
  const secure = Object.getOwnPropertyDescriptor(globalThis, 'isSecureContext');
  const clipboard = Object.getOwnPropertyDescriptor(globalThis.navigator, 'clipboard');
  Object.defineProperty(globalThis, 'isSecureContext', { value: true, configurable: true });
  Object.defineProperty(globalThis.navigator, 'clipboard', { value: { writeText: async (text) => { copied.push(text); } }, configurable: true });
  const clickedFeature = { value: {
    gene: 'dnaA', label: 'dnaA', product: '', recordId: 'REC', location: '1..30',
    detailRows: [{ key: 'type', label: 'Feature type', value: 'CDS' }, { key: 'length', label: 'Length', value: '30 bp' }]
  } };
  const { copyClickedFeatureDetails } = createClickedFeatureCopy({ clickedFeature });
  try {
    copyClickedFeatureDetails();
    await new Promise((resolve) => setImmediate(resolve));
    assert.deepEqual(copied.at(-1)?.split('\n'), ['dnaA', 'REC · 1..30', 'Feature type: CDS', 'Length: 30 bp']);
    await setUiLocale('ja', async () => ({ default: { 'Feature type': '種類', Length: '長さ', '{label}: {value}': '{label}：{value}' } }));
    copyClickedFeatureDetails();
    await new Promise((resolve) => setImmediate(resolve));
    assert.deepEqual(copied.at(-1)?.split('\n'), ['dnaA', 'REC · 1..30', '種類：CDS', '長さ：30 bp']);
  } finally {
    await setUiLocale(SOURCE_LOCALE);
    if (secure) Object.defineProperty(globalThis, 'isSecureContext', secure); else delete globalThis.isSecureContext;
    if (clipboard) Object.defineProperty(globalThis.navigator, 'clipboard', clipboard); else delete globalThis.navigator.clipboard;
  }
});
