// A Result an older gbdraw drew may hold a fill or stroke a browser drops.
// Session Load admits it through the page's DOMPurify, which trims each
// attribute value and writes the document as HTML before the XML parse: these
// cases read the paint the browser draws on the DOM the app builds, through
// the real admissions (no page boot: the modules and the vendored DOMPurify only).
const { test, expect } = require('@playwright/test');

const NBSP = '\u00a0';
const NEL = '\u0085';
const IDEOGRAPHIC_SPACE = '\u3000';

test('Load draws a stored paint a browser drops as Python writes it now, on the sanitized DOM', async ({ page }) => {
  await page.goto('/');
  await page.addScriptTag({ url: '/gbdraw/web/vendor/dompurify/purify.min.js' });
  const svg = (body) => `<svg xmlns="http://www.w3.org/2000/svg" width="10" height="10">${body}</svg>`;
  const cases = {
    // Spaces around, and character references (`&#10;`, `&#9;`) the HTML
    // writer writes as the characters, which the XML parse reads as spaces.
    undrawn: svg(`<path id="f0001" d="M0 0H5V5Z" fill=" rgb(50%, 128, 128) " stroke="&#10;rgba(50%, 128, 128, 50%)&#9;"/>`
      + '<path id="p2" d="M0 0H5V5Z" fill="rgb(50%,&#10;128,&#09;128)"/>'
      + `<path id="p3" d="M0 0H5V5Z" fill="${NEL}rgb(50%, 128, 128)${NEL}"/>`
      + `<path id="p4" d="M0 0H5V5Z" fill="${NBSP}#ff0000${NBSP}" stroke="${IDEOGRAPHIC_SPACE}red"/>`),
    // A no-break space in a label, which the HTML writer writes as `&nbsp;`,
    // with a paint that has Load parse the Result.
    labelNbsp: svg(`<path id="f0001" d="M0 0H5V5Z" fill="rgb(50%, 128, 128)"/><text id="t1">a${NBSP}b</text>`),
    // A Result Python wrote with a no-break space inside a paint (a Default
    // color `rgb(50%, 128, 128)`), as an older sanitizer stored it: DOMPurify
    // without the character reference, which writes `&nbsp;`.
    devStoredNbsp: { devSanitized: svg(`<path id="f0001" d="M0 0H5V5Z" fill="rgb(50%,${NBSP}128,${NBSP}128)"/>`) },
    // Paints a browser draws as stored: the Result keeps its sanitized bytes.
    drawn: svg(`<path id="f0001" d="M0 0H5V5Z" fill=" rgb(1, 2, 3) " stroke="&#10;rgba(1, 2, 3, 0.5)"/>`
      + `<path id="p4" d="M0 0H5V5Z" fill="${NBSP}#ff0000${NBSP}" stroke=" url(#g) "/>`)
  };
  // Stored attribute values the Load plan reads as the DOM Load builds holds them.
  const storedValues = [
    'rgb(50%,&nbsp;128,&nbsp;128)', '&nbsp;red&nbsp;', ' a&#160;b ', '&#10;red&#9;', '&#13;red', 'a\tb\r\nc\rd',
    '&amp;&lt;&gt;&quot;&apos;', `${IDEOGRAPHIC_SPACE}red\ufeff`, `${NEL}red${NEL}`,
    '&#x110000;', '&#99999999;red', '&#0;red', '&#xD800;', '&#xDFFF;', '&#x80;&#x81;&#x85;&#x8d;&#x8F;&#x90;&#x9d;&#x9F;',
    '&#x10FFFF;'
  ];
  const outcome = await page.evaluate(async ({ contents, storedValues }) => {
    const origin = window.location.origin;
    const ingestion = await import(`${origin}/gbdraw/web/js/services/svg-result-ingestion.js`);
    const catalogs = await import(`${origin}/gbdraw/web/js/services/feature-catalog.js`);
    const { SVG_SANITIZE_OPTIONS, sanitizeSvgContent } = await import(`${origin}/gbdraw/web/js/services/svg-sanitization.js`);
    const catalog = () => ({
      schema: catalogs.FEATURE_CATALOG_SCHEMA,
      items: [{
        resultIndex: 0, resultName: 'diagram.svg', recordKeys: ['record-a'],
        features: [{ svgId: 'f0001', recordKey: 'record-a', biologicalFeatureId: 'feature-a', fillColor: '#aaaaaa',
          drawnSelector: { hash: 'f0001', location: '0..3', recordLocation: 'record-a:0..3:+' } }],
        biologicalFeatures: [{ recordKey: 'record-a', biologicalFeatureId: 'feature-a', stableFeatureId: 'stable-a',
          record_id: 'record-a', type: 'CDS', start: 0, end: 3, strand: 1,
          anchorProfile: { precision: 'exact', operator: 'single', partOrder: 'biological', strand: '+' } }],
        orthogroups: [], annotations: [], comparisonMatches: []
      }]
    });
    // The paints the browser draws for each element with an id, and its text.
    const drawn = (text) => {
      const parsed = new DOMParser().parseFromString(text, 'image/svg+xml');
      const host = document.body.appendChild(document.createElement('div'));
      const root = host.appendChild(document.importNode(parsed.documentElement, true));
      const paints = Object.fromEntries(Array.from(root.querySelectorAll('[id]')).map((element) => {
        const style = getComputedStyle(element);
        return [element.id, element.localName === 'text' ? element.textContent : [style.fill, style.stroke]];
      }));
      host.remove();
      return paints;
    };
    const load = (content) => {
      const results = [{ name: 'diagram.svg', content }];
      const admission = catalogs.admitFeatureCatalog(catalog(), results, { mode: 'linear' });
      const mutationPlan = ingestion.createSavedResultPlan(results, admission, null);
      try {
        const [loaded] = ingestion.admitCurrentSessionResults(ingestion.createCurrentSessionResultSource(results, admission), {
          mutationPlan, sanitizer: window.DOMPurify, parser: DOMParser, displayChecks: { bindsComposition: null }
        });
        return {
          plan: mutationPlan.kind,
          keptBytes: loaded.content === sanitizeSvgContent(content, window.DOMPurify),
          drawn: drawn(loaded.content)
        };
      } catch (error) {
        return { plan: mutationPlan.kind, error: String(error?.message ?? error) };
      }
    };
    const legacy = (content) => {
      try {
        const [admitted] = ingestion.admitLegacyImportedResults(
          ingestion.createLegacyImportResultSource([{ name: 'diagram.svg', content }]),
          { sanitizer: window.DOMPurify, parser: DOMParser, displayChecks: null }
        );
        return { drawn: drawn(admitted.content) };
      } catch (error) {
        return { error: String(error?.message ?? error) };
      }
    };
    const stored = (content) => (typeof content === 'string' ? content : window.DOMPurify.sanitize(content.devSanitized, SVG_SANITIZE_OPTIONS));
    const domValue = (value) => new DOMParser().parseFromString(
      sanitizeSvgContent(`<svg xmlns="http://www.w3.org/2000/svg"><path id="m" fill="${value}"/></svg>`, window.DOMPurify), 'image/svg+xml'
    ).querySelector('#m').getAttribute('fill');
    return {
      storedText: stored(contents.devStoredNbsp),
      reads: storedValues.map((value) => [value, ingestion.sanitizedAttributeValue(value), domValue(value)]),
      ...Object.fromEntries(Object.entries(contents).map(([name, content]) => [name, { load: load(stored(content)), legacy: legacy(stored(content)) }]))
    };
  }, { contents: cases, storedValues });

  const gray = 'rgb(128, 128, 128)';
  const undrawn = {
    f0001: [gray, 'rgba(128, 128, 128, 0.5)'],
    p2: [gray, 'none'],
    p3: [gray, 'none'],
    p4: ['rgb(255, 0, 0)', 'rgb(255, 0, 0)']
  };
  expect.soft(outcome.undrawn).toEqual({
    load: { plan: 'MUTATING', keptBytes: false, drawn: undrawn },
    legacy: { drawn: undrawn }
  });
  const labelNbsp = { f0001: [gray, 'none'], t1: `a${NBSP}b` };
  expect.soft(outcome.labelNbsp).toEqual({
    load: { plan: 'MUTATING', keptBytes: false, drawn: labelNbsp },
    legacy: { drawn: labelNbsp }
  });
  // The bytes an older sanitizer stored, and the plan that draws them gray.
  expect.soft(outcome.storedText).toContain('fill="rgb(50%,&nbsp;128,&nbsp;128)"');
  const devStoredNbsp = { f0001: [gray, 'none'] };
  expect.soft(outcome.devStoredNbsp).toEqual({
    load: { plan: 'MUTATING', keptBytes: false, drawn: devStoredNbsp },
    legacy: { drawn: devStoredNbsp }
  });
  // The plan reads each stored value as DOMPurify and the XML parse do.
  for (const [value, planned, dom] of outcome.reads) expect.soft(planned, value).toBe(dom);
  expect.soft(outcome.drawn.load).toMatchObject({ plan: 'EMPTY', keptBytes: true });
  expect.soft(outcome.drawn.load.drawn.f0001).toEqual(['rgb(1, 2, 3)', 'rgba(1, 2, 3, 0.5)']);
  expect.soft(outcome.drawn.load.drawn.p4[0]).toBe('rgb(255, 0, 0)');
});
