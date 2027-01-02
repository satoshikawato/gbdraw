// The behavior of the Gallery's pages, `/gallery/` and `/gallery/<id>`, and of the palettes page.
// tools/hosted_pages/gallery.py writes the first two, and tests/test_hosted_pages.py reads their text;
// here only what a browser does with them. Elements are found by id, role, address, or by the data that
// the pages are written from, never by their wording.
const { test, expect } = require('@playwright/test');
const { execFileSync } = require('node:child_process');
const { createReadStream, readFileSync, statSync } = require('node:fs');
const { createServer } = require('node:http');
const { basename, extname, join, normalize, resolve } = require('node:path');
const { gunzipSync } = require('node:zlib');
const { makeTempDirSync, removeTempDir } = require('./helpers/temp-dir.cjs');

const repoRoot = resolve(process.env.GBDRAW_REPO || process.cwd());
const webRoot = join(repoRoot, 'gbdraw/web');

const contentTypes = {
  '.css': 'text/css; charset=utf-8',
  '.html': 'text/html; charset=utf-8',
  '.js': 'text/javascript; charset=utf-8',
  '.json': 'application/json; charset=utf-8',
  '.png': 'image/png',
  '.svg': 'image/svg+xml',
  '.webp': 'image/webp'
};

const readGalleryJson = (name) => JSON.parse(readFileSync(join(webRoot, 'gallery', name), 'utf8'));
const examples = readGalleryJson('examples.json');
const pagePath = (example) => `/gallery/${example.id}`;
/** The address of a file that the catalog or a tutorial names relative to `/gallery/`. */
const fileAddress = (reference) => new URL(reference, 'http://site/gallery/').pathname;
const exampleOf = (id) => {
  const example = examples.find((entry) => entry.id === id);
  if (!example) throw new Error(`The Gallery has no example ${id}.`);
  return example;
};
const plainText = (markup) => markup.replace(/<\/?i>/g, '');
const italics = (markup) => Array.from(markup.matchAll(/<i>(.*?)<\/i>/g), (match) => match[1]);
const examplesWith = (tags) => examples.filter((example) => tags.every((tag) => example.tags.includes(tag)));

// The site's own writer makes the pages, as in the hosted bundle.
const WRITE_GALLERY_PAGES = `
import sys
from pathlib import Path
from tools.hosted_pages.gallery import gallery_pages
from tools.hosted_pages.page import write_page
for page in gallery_pages():
    write_page(Path(sys.argv[1]), page)
`;

let pagesRoot;
let server;
let baseUrl;

/** The file at an address: a generated page, else a file of the Web app's folder. */
const fileAt = (address) => {
  const path = normalize(decodeURIComponent(address));
  const name = path.endsWith('/') ? `${path}index.html` : extname(path) ? path : `${path}.html`;
  return [pagesRoot, webRoot].map((root) => join(root, name))
    .find((file) => statSync(file, { throwIfNoEntry: false })?.isFile());
};

test.beforeAll(async () => {
  pagesRoot = makeTempDirSync('gbdraw-gallery-pages-');
  execFileSync('python3', ['-c', WRITE_GALLERY_PAGES, pagesRoot], { cwd: repoRoot, stdio: 'pipe' });
  server = createServer((request, response) => {
    const file = fileAt(new URL(request.url || '/', 'http://site').pathname);
    if (!file) {
      response.writeHead(404);
      response.end('Not found');
      return;
    }
    response.writeHead(200, { 'Content-Type': contentTypes[extname(file)] || 'application/octet-stream' });
    createReadStream(file).pipe(response);
  });
  await new Promise((resolveServer, rejectServer) => {
    server.once('error', rejectServer);
    server.listen(0, '127.0.0.1', resolveServer);
  });
  baseUrl = `http://127.0.0.1:${server.address().port}`;
});

test.afterAll(async () => {
  await new Promise((resolveClose) => server.close(resolveClose));
  removeTempDir(pagesRoot);
});

let pageErrors;

test.beforeEach(({ page }) => {
  pageErrors = [];
  page.on('pageerror', (error) => pageErrors.push(error.message));
});

test.afterEach(() => {
  expect(pageErrors).toEqual([]);
});

const open = (page, address, waitUntil = 'domcontentloaded') => page.goto(`${baseUrl}${address}`, { waitUntil });
const tabOf = (page, section) => page.locator(`[role="tab"][aria-controls="${section}"]`);
const card = (page, example) => page.locator(`#sample-list a.sample-card[href*="${pagePath(example)}"]`);
const visibleCards = (page) => page.locator('#sample-list a.sample-card:visible');
const tagFilter = (page, tag) => page.locator('#tag-filter-list').getByRole('button', { name: tag, exact: true });
const isLoaded = (image) => image.evaluate((element) => element.complete && element.naturalWidth > 0);
/** The sections of an example's page, in the order of its tabs. */
const sectionsOf = (page) => page.getByRole('tab').evaluateAll(
  (tabs) => tabs.map((tab) => tab.getAttribute('aria-controls'))
);

const expectOpenSection = async (page, section) => {
  await expect(page.locator('.tab-panel:visible')).toHaveCount(1);
  await expect(page.locator(`#${section}`)).toBeVisible();
  await expect(page.locator('[role="tab"][aria-selected="true"]')).toHaveCount(1);
  await expect(tabOf(page, section)).toHaveAttribute('aria-selected', 'true');
};

const expectFilteredBy = async (page, tags) => {
  const shown = examplesWith(tags);
  await expect(visibleCards(page)).toHaveCount(shown.length);
  for (const example of shown) await expect(card(page, example)).toBeVisible();
  await expect(page.locator('#tag-filter-list [aria-pressed="true"]')).toHaveCount(tags.length);
  for (const tag of tags) await expect(tagFilter(page, tag)).toHaveAttribute('aria-pressed', 'true');
  await expect(page.locator('#no-tag-matches')).toBeVisible({ visible: shown.length === 0 });
  await expect(page.locator('#clear-tag-filters')).toBeVisible({ visible: tags.length > 0 });
  const counts = tags.length ? [shown.length, examples.length] : [examples.length];
  await expect.poll(async () => (await page.locator('#sample-count').innerText()).match(/\d+/g)?.map(Number))
    .toEqual(counts);
  expect(new URL(page.url()).searchParams.getAll('tags')).toEqual(tags);
};

test('Circular Palette Explorer recolors one semantic SVG across all built-in palettes', async ({ page }) => {
  await page.goto(`${baseUrl}/gallery/palettes/`, { waitUntil: 'domcontentloaded' });

  const paletteSelect = page.getByLabel('Palette', { exact: true });
  await expect(paletteSelect).toBeEnabled();
  await expect(paletteSelect.locator('option')).toHaveCount(55);
  await expect(page.locator('#palette-preview svg')).toHaveCount(1);

  const paletteMismatches = await page.evaluate(async () => {
    const response = await fetch('./palettes.json');
    const data = await response.json();
    const select = document.querySelector('#palette-select');
    const defaultPalette = data.palettes[data.defaultPalette];
    const mismatches = [];
    Object.entries(data.palettes).forEach(([name, palette]) => {
      select.value = name;
      select.dispatchEvent(new Event('change', { bubbles: true }));
      document.querySelectorAll('#palette-preview [data-palette-key]').forEach((element) => {
        const role = element.dataset.paletteKey;
        const attribute = element.dataset.paletteAttribute || 'fill';
        const expected = String(
          palette[role] || palette.default || defaultPalette[role] || defaultPalette.default
        ).toLowerCase();
        const actual = String(element.getAttribute(attribute) || '').toLowerCase();
        if (actual !== expected) mismatches.push(`${name}:${role}:${actual}:${expected}`);
      });
    });
    return mismatches;
  });
  expect(paletteMismatches).toEqual([]);

  const cds = page.locator('#palette-preview [data-palette-key="CDS"]').first();
  await paletteSelect.selectOption('default');
  await expect(cds).toHaveAttribute('fill', '#54bcf8');

  await paletteSelect.selectOption('orchid');
  await expect(cds).toHaveAttribute('fill', '#c25792');
  await expect(page.locator('#selected-palette-name')).toHaveText('orchid');
  await expect(page).toHaveURL(`${baseUrl}/gallery/palettes/?palette=orchid`);

  await paletteSelect.selectOption('ajisai');
  const ncRnaSwatch = page.locator('.palette-swatch').filter({ hasText: 'ncRNA' });
  // ajisai lists no ncRNA, so its swatch shows the palette's default colour.
  await expect(ncRnaSwatch.locator('code')).toHaveText('#aebccb');

  await page.setViewportSize({ width: 390, height: 844 });
  // The header takes its two-row layout in the page's resize event, which can run after setViewportSize returns.
  await expect.poll(() => page.evaluate(
    () => document.documentElement.scrollWidth > document.documentElement.clientWidth + 1
  )).toBe(false);
});

// The largest screenshot of these tutorials is the finished figure, at a width that shows its labels.
const FINISHED_FIGURES = {
  HmmtDNA_basic_circular: ['manual-04-01-final-preview.webp', 3000],
  lambda_basic_linear: ['manual-05-01-final-preview.webp', 4000],
  hepatoplasmataceae_collinear: ['manual-07-03-collinear-overview.webp', 4000],
  majanivirus_orthogroup: ['manual-07-01-orthogroup-preview.webp', 4000],
  'tobacco-chloroplast': ['manual-08-02-chloroplast-preview.webp', 3000]
};

for (const example of examples) {
  test(`Gallery example ${example.id} opens from its old address with its figure, images and files`, async ({ page }) => {
    test.setTimeout(90_000);
    await open(page, `/gallery/#${example.id}`);
    await expect(page).toHaveURL(`${baseUrl}${pagePath(example)}`);
    await expectOpenSection(page, 'Preview');
    await expect(card(page, example)).toHaveAttribute('aria-current', 'page');
    // The title and the description show their italics, not the markup.
    for (const [id, markup] of [['#selected-title', example.title], ['#selected-description', example.description]]) {
      await expect(page.locator(id)).toHaveText(plainText(markup));
      await expect(page.locator(`${id} i`)).toHaveText(italics(markup));
    }

    const figure = page.frameLocator('#demo-frame');
    await expect(figure.locator('svg[data-gbdraw-interactive-svg="true"]')).toBeVisible({ timeout: 30_000 });
    await expect(figure.locator('#gbdraw-viewport-controls')).toBeVisible();
    await expect(page.locator('#frame-loading')).toBeHidden();

    await tabOf(page, 'Tutorial').click();
    const images = page.locator('#Tutorial .tutorial-media img');
    await expect(images).not.toHaveCount(0);
    for (const image of await images.all()) {
      await image.scrollIntoViewIfNeeded();
      await expect.poll(() => isLoaded(image), { timeout: 15_000 }).toBe(true);
    }
    if (example.id in FINISHED_FIGURES) {
      const [name, width] = FINISHED_FIGURES[example.id];
      expect(await images.and(page.locator(`[src$="/${name}"]`)).evaluate((image) => image.naturalWidth))
        .toBeGreaterThan(width);
    }

    await tabOf(page, 'Files').click();
    for (const file of [example.svg, example.session, example.thumbnail]) {
      const link = page.locator(`#Files a[href="${fileAddress(file)}"]`);
      await expect(link).toBeVisible();
      await expect(link).toHaveAttribute('download', basename(file));
    }
  });
}

test('Gallery index lists the examples; a card opens its page and Back returns', async ({ page }) => {
  await open(page, '/gallery/');
  expect(await visibleCards(page).evaluateAll((links) => links.map((link) => link.getAttribute('href'))))
    .toEqual(examples.map((example) => `${baseUrl}${pagePath(example)}`));
  for (const thumbnail of await visibleCards(page).locator('img').all()) {
    await thumbnail.scrollIntoViewIfNeeded();
    await expect.poll(() => isLoaded(thumbnail)).toBe(true);
  }

  const [first, second] = examples;
  await card(page, first).click();
  await expect(page).toHaveURL(`${baseUrl}${pagePath(first)}`);
  await expectOpenSection(page, 'Preview');
  // The next example opens at the same tab, and Back returns to the tab that was open.
  await tabOf(page, 'Tutorial').click();
  await card(page, second).click();
  await expect(page).toHaveURL(`${baseUrl}${pagePath(second)}#Tutorial`);
  await expectOpenSection(page, 'Tutorial');
  await page.goBack({ waitUntil: 'domcontentloaded' });
  await expect(page).toHaveURL(`${baseUrl}${pagePath(first)}#Tutorial`);
  await expectOpenSection(page, 'Tutorial');
  await page.goBack({ waitUntil: 'domcontentloaded' });
  await expect(page).toHaveURL(`${baseUrl}/gallery/`);
  await expect(visibleCards(page)).toHaveCount(examples.length);
});

test('Gallery opens every tab of an example by click and by address', async ({ page }) => {
  const path = pagePath(exampleOf('HmmtDNA_basic_circular'));
  await open(page, path);
  const sections = await sectionsOf(page);
  expect(sections).toContain('Preview');
  // From the last to the first, so that every click changes the tab.
  for (const section of sections.toReversed()) {
    const address = `${baseUrl}${path}${section === 'Preview' ? '' : `#${section}`}`;
    await tabOf(page, section).click();
    await expectOpenSection(page, section);
    await expect(page).toHaveURL(address);
    // On a new load the section comes from the address alone.
    await page.reload({ waitUntil: 'domcontentloaded' });
    await expectOpenSection(page, section);
    await expect(page).toHaveURL(address);
  }
  for (const section of sections) {
    await page.evaluate((hash) => { window.location.hash = hash; }, section);
    await expectOpenSection(page, section);
  }
});

for (const width of [1440, 390]) {
  test(`Gallery opens a tutorial by its address at the top of the page at ${width} px`, async ({ page }) => {
    await page.setViewportSize({ width, height: 844 });
    await open(page, `${pagePath(exampleOf('hepatoplasmataceae_collinear'))}#Tutorial`, 'load');
    await expectOpenSection(page, 'Tutorial');
    // The browser scrolls to the address's section in a frame after the load.
    await page.evaluate(() => new Promise((done) => {
      requestAnimationFrame(() => requestAnimationFrame(done));
    }));
    expect(await page.evaluate(() => window.scrollY)).toBe(0);
  });
}

test('Gallery tab controls support keyboard navigation', async ({ page }) => {
  await open(page, pagePath(exampleOf('HmmtDNA_basic_circular')));
  const sections = await sectionsOf(page);
  const last = sections.at(-1);
  const steps = [
    ['ArrowRight', sections[1]],
    ['ArrowRight', sections[2]],
    ['End', last],
    ['ArrowRight', sections[0]],
    ['ArrowLeft', last],
    ['Home', sections[0]]
  ];
  await tabOf(page, sections[0]).focus();
  for (const [key, section] of steps) {
    await page.keyboard.press(key);
    await expect(tabOf(page, section)).toBeFocused();
    await expectOpenSection(page, section);
  }
});

test('Gallery tags filter the list and stay chosen on another page and after a reload', async ({ page }) => {
  await open(page, '/gallery/');
  await expectFilteredBy(page, []);
  await tagFilter(page, 'Linear').click();
  await expectFilteredBy(page, ['Linear']);
  await tagFilter(page, 'LOSAT').click();
  await expectFilteredBy(page, ['Linear', 'LOSAT']);

  const example = exampleOf('vibrio-harveyi-group-collinear');
  await card(page, example).click();
  await expect(page).toHaveURL(new RegExp(`${pagePath(example)}\\?`));
  await expectFilteredBy(page, ['Linear', 'LOSAT']);
  await page.reload({ waitUntil: 'domcontentloaded' });
  await expectFilteredBy(page, ['Linear', 'LOSAT']);

  // The open example's own tags are the same filter.
  const ownTag = page.locator('#selected-tags').getByRole('button', { name: 'Multi-record', exact: true });
  await ownTag.click();
  await expect(ownTag).toHaveAttribute('aria-pressed', 'true');
  await expectFilteredBy(page, ['Linear', 'LOSAT', 'Multi-record']);
  await page.locator('nav.breadcrumb a').click();
  await expect(page).toHaveURL(/\/gallery\/\?/);
  await expectFilteredBy(page, ['Linear', 'LOSAT', 'Multi-record']);
  await tagFilter(page, 'Linear').click();
  await expectFilteredBy(page, ['LOSAT', 'Multi-record']);
  await page.locator('#clear-tag-filters').click();
  await expectFilteredBy(page, []);
  await expect(page).toHaveURL(`${baseUrl}/gallery/`);
});

test('Gallery opens the first matching example, at the open tab, when a tag hides the open one', async ({ page }) => {
  await open(page, `${pagePath(exampleOf('HmmtDNA_basic_circular'))}#Tutorial`);
  await tagFilter(page, 'LOSAT').click();
  const [first] = examplesWith(['LOSAT']);
  await expect(page).toHaveURL(`${baseUrl}${pagePath(first)}?tags=LOSAT#Tutorial`);
  await expect(card(page, first)).toHaveAttribute('aria-current', 'page');
  await expectFilteredBy(page, ['LOSAT']);
  await expectOpenSection(page, 'Tutorial');
});

for (const { width, height, id, tag, hash, filterAt } of [
  { width: 390, height: 844, id: 'HmmtDNA_basic_circular', tag: 'LOSAT', hash: '', filterAt: 0 },
  { width: 390, height: 844, id: 'HmmtDNA_basic_circular', tag: 'LOSAT', hash: '#Tutorial', filterAt: 0 },
  // Tutorial images above the filter load after the page is placed. When few examples match, the page ends
  // soon after the filter, so the filter is placed low (800 px), where the new page can keep it.
  { width: 768, height: 1024, id: 'lambda_basic_linear', tag: 'Multi-record', hash: '#Tutorial', filterAt: 800 }
]) {
  test(`Gallery keeps the tag filter in its place in one column when a tag opens another example, at ${hash || 'Preview'}, ${width} px`, async ({ page }) => {
    await page.setViewportSize({ width, height });
    await open(page, `${pagePath(exampleOf(id))}${hash}`, 'load');
    const filter = page.locator('#tag-filter-list');
    const filterTop = () => filter.evaluate((element) => element.getBoundingClientRect().top);
    await filter.evaluate((element) => element.scrollIntoView({ block: 'center' }));
    if (filterAt) await page.evaluate((shift) => window.scrollBy(0, shift), (await filterTop()) - filterAt);
    // The place to keep is the filter's place at the click. An image that loads near the filter can move it by a
    // fraction of a pixel; the click then finds the tag not yet stable and scrolls it into view again first.
    await filter.evaluate((element) => element.addEventListener('click', () => {
      window.sessionStorage.setItem('test-filter-top', String(element.getBoundingClientRect().top));
    }, { capture: true, once: true }));
    await tagFilter(page, tag).click();
    const [first] = examplesWith([tag]);
    await expect(page).toHaveURL(`${baseUrl}${pagePath(first)}?tags=${encodeURIComponent(tag)}${hash}`);
    // The browser scrolls to the address's section in a frame after the load; the images near the filter load then.
    await page.waitForLoadState('networkidle');
    await page.evaluate(() => new Promise((done) => {
      requestAnimationFrame(() => requestAnimationFrame(done));
    }));
    const before = await page.evaluate(() => window.sessionStorage.getItem('test-filter-top'));
    expect(before).not.toBeNull();
    expect(Math.abs((await filterTop()) - Number(before))).toBeLessThanOrEqual(2);
  });
}

test('Gallery opens the list at its top, and where it was when an example was chosen from it', async ({ page }) => {
  await page.setViewportSize({ width: 1440, height: 900 });
  const [chosen, last] = examples.slice(-2);
  const panel = page.locator('.sample-panel');
  const listTop = () => panel.evaluate((element) => element.scrollTop);
  await open(page, pagePath(last));
  expect(await listTop()).toBe(0);
  await card(page, chosen).scrollIntoViewIfNeeded();
  const place = await listTop();
  expect(place).toBeGreaterThan(0);
  await card(page, chosen).click();
  await expect(page).toHaveURL(`${baseUrl}${pagePath(chosen)}`);
  await expect.poll(listTop).toBe(place);
  // A page opened otherwise shows the top of the list.
  await page.reload({ waitUntil: 'domcontentloaded' });
  expect(await listTop()).toBe(0);
  // A click on the open example's card opens no page; it loads the figure again, and the list stays.
  await card(page, chosen).scrollIntoViewIfNeeded();
  const openPlace = await listTop();
  expect(openPlace).toBeGreaterThan(0);
  const navigated = page.waitForEvent('framenavigated');
  await card(page, chosen).click();
  expect(await navigated).not.toBe(page.mainFrame());
  await expect(page).toHaveURL(`${baseUrl}${pagePath(chosen)}`);
  expect(await listTop()).toBe(openPlace);
  // A click on the open example's card at another tab opens no page, and keeps no place for one.
  await tabOf(page, 'Tutorial').click();
  await card(page, chosen).scrollIntoViewIfNeeded();
  expect(await listTop()).toBeGreaterThan(0);
  await card(page, chosen).click();
  await expect(page).toHaveURL(`${baseUrl}${pagePath(chosen)}#Tutorial`);
  await page.locator('nav.breadcrumb a').click();
  await expect(page).toHaveURL(`${baseUrl}/gallery/`);
  await card(page, last).click();
  await expect(page).toHaveURL(`${baseUrl}${pagePath(last)}`);
  expect(await listTop()).toBe(0);
});

test('Gallery loads the open figure again without a step in the history', async ({ page }) => {
  const [previous, opened] = examples.slice(0, 2);
  await open(page, pagePath(previous));
  await open(page, pagePath(opened));
  for (let click = 0; click < 3; click += 1) {
    const navigated = page.waitForEvent('framenavigated');
    await card(page, opened).click();
    expect(await navigated).not.toBe(page.mainFrame());
    await expect(page.locator('#frame-loading')).toBeHidden();
  }
  await expect(page).toHaveURL(`${baseUrl}${pagePath(opened)}`);
  // One Back leaves the page, however often the figure was loaded.
  await page.goBack();
  await expect(page).toHaveURL(`${baseUrl}${pagePath(previous)}`);
});

test('Gallery keeps the open example when no example has the chosen tags', async ({ page }) => {
  const example = exampleOf('HmmtDNA_basic_circular');
  const path = pagePath(example);
  await open(page, path);
  // A filter tag of the open example keeps it open; then a second filter tag that no example has with the first.
  const filterTags = await page.locator('#tag-filter-list button').allTextContents();
  const tags = example.tags.filter((tag) => filterTags.includes(tag))
    .flatMap((own) => filterTags.map((other) => [own, other]))
    .find((pair) => examplesWith(pair).length === 0);
  if (!tags) throw new Error(`Every filter tag of ${example.id} shares an example with every other filter tag.`);
  for (const tag of tags) await tagFilter(page, tag).click();
  await expectFilteredBy(page, tags);
  expect(new URL(page.url()).pathname).toBe(path);
  await expect(page.locator('#Preview')).toBeVisible();

  // A tag that no example has is not a filter.
  await open(page, '/gallery/?tags=no-such-tag');
  await expect(visibleCards(page)).toHaveCount(examples.length);
});

test('Gallery copies the address of the open tab and the command', async ({ page }) => {
  await page.addInitScript(() => {
    Object.defineProperty(navigator, 'clipboard', {
      value: { writeText: async (text) => { window.__copiedText = text; } },
      configurable: true
    });
  });
  const example = exampleOf('HmmtDNA_ATskew');
  // The address holds the chosen tags; the copied one does not.
  await open(page, `${pagePath(example)}?tags=${example.tags[0]}#Command`);
  for (const [button, copied] of [
    [page.locator('#copy-link'), `${baseUrl}${pagePath(example)}#Command`],
    [page.locator('#copy-command'), example.command]
  ]) {
    const label = await button.innerText();
    await button.click();
    await expect.poll(() => page.evaluate(() => window.__copiedText)).toBe(copied);
    // The button says so for a moment.
    await expect(button).not.toHaveText(label);
    await expect(button).toHaveText(label);
  }
});

test('Gallery opens tutorial images at natural size in a modal', async ({ page }) => {
  const address = `${pagePath(exampleOf('BGC0000708-BGC0000713'))}#Tutorial`;
  await open(page, address);
  const ownImage = page.locator('img[src$="manual-12-01-orthogroup-popup.webp"]');
  const image = page.locator('#Tutorial').locator(ownImage);
  await image.scrollIntoViewIfNeeded();
  await expect.poll(() => isLoaded(image)).toBe(true);
  const naturalSize = await image.evaluate((element) => [element.naturalWidth, element.naturalHeight]);

  await image.click();
  const dialog = page.getByRole('dialog');
  await expect(dialog).toBeVisible();
  const fullSize = dialog.getByRole('img');
  await expect.poll(() => isLoaded(fullSize)).toBe(true);
  expect(await fullSize.evaluate((element) => [element.clientWidth, element.clientHeight])).toEqual(naturalSize);
  await expect(page).toHaveURL(`${baseUrl}${address}`);

  await fullSize.click();
  await expect(dialog).toBeHidden();
  // With the page's script the image is a button: Enter and Space open it.
  const button = page.locator('#Tutorial .tutorial-media__button').filter({ has: ownImage });
  await expect(button).toHaveRole('button');
  for (const key of ['Enter', 'Space']) {
    await button.focus();
    await page.keyboard.press(key);
    await expect(dialog).toBeVisible();
    await page.keyboard.press('Escape');
    await expect(dialog).toBeHidden();
  }
});

for (const arrival of ['after', 'before']) {
  test(`Gallery names a tutorial image that fails ${arrival} the page's script runs`, async ({ page }) => {
    const example = exampleOf('hepatoplasmataceae_collinear');
    const [step] = readGalleryJson(example.tutorial).manualSteps;
    const source = fileAddress(step.operations[0].media.src);
    let failed;
    const failure = new Promise((resolveFailure) => { failed = resolveFailure; });
    page.on('requestfailed', (request) => {
      if (new URL(request.url()).pathname === source) failed();
    });
    await page.route(`**${source}`, (route) => route.abort());
    if (arrival === 'before') {
      await page.route('**/gallery/gallery.js', async (route) => {
        await failure;
        await route.continue();
      });
    }
    await page.setViewportSize({ width: 1440, height: 2400 });
    await open(page, `${pagePath(example)}${arrival === 'before' ? '#Tutorial' : ''}`);
    await tabOf(page, 'Tutorial').click();
    const figure = page.locator('#Tutorial .tutorial-media').first();
    await expect(figure).toContainText(source);
    await expect(figure.locator('img')).toHaveCount(0);
    // The images that did not fail, and those not asked for yet, stay.
    await expect(page.locator('#Tutorial .panel-status--error')).toHaveCount(1);
    await expect(page.locator('#Tutorial .tutorial-media img').first()).toBeVisible();
  });
}

test('Gallery keeps input file names on one line in the tutorial tables', async ({ page }) => {
  const example = exampleOf('BGC0000708-BGC0000713');
  const names = readGalleryJson(example.tutorial).downloads
    .map((download) => download.targetName).filter((name) => name.endsWith('.gbk'));
  await open(page, `${pagePath(example)}#Tutorial`);
  const lines = await page.locator('#Tutorial .tutorial-table td').evaluateAll((cells, wanted) => cells
    .filter((cell) => wanted.includes(cell.textContent.trim()))
    .map((cell) => {
      const range = document.createRange();
      range.selectNodeContents(cell);
      return [cell.textContent.trim(), range.getClientRects().length];
    }), names);
  expect(lines).toEqual(names.map((name) => [name, 1]));
});

test('Gallery shows the region annotations of the chloroplast example', async ({ page }) => {
  await open(page, pagePath(exampleOf('tobacco-chloroplast')));
  const figure = page.frameLocator('#demo-frame');
  for (const id of ['lsc', 'irb', 'ssc', 'ira', 'irb_tint']) {
    await expect(figure.locator(`[data-gbdraw-annotation-id="${id}"]`)).toHaveCount(1);
  }
});

test('The two-species Vibrio figure holds the data of its features and comparison blocks', () => {
  const svgPath = join(webRoot, 'gallery', exampleOf('vibrio-harveyi-group-collinear').svg);
  expect(statSync(svgPath).size).toBeLessThan(40 * 1024 * 1024);
  const svgSource = readFileSync(svgPath, 'utf8');
  expect(svgSource).toContain('gbdraw-interactive-feature-script');
  expect(svgSource).toContain('data-encoding="gzip-base64"');
  const encodedMetadata = svgSource.match(
    /<metadata[^>]*id="gbdraw-interactive-feature-metadata"[^>]*>([^<]+)<\/metadata>/
  )?.[1];
  expect(encodedMetadata).toBeTruthy();
  const metadata = JSON.parse(gunzipSync(Buffer.from(encodedMetadata, 'base64')).toString('utf8'));
  expect(metadata.schema).toBe(5);
  expect(metadata.items).toHaveLength(1);
  expect(metadata.items[0].features).toHaveLength(9_375);
  // File-level LOSATP databases (PD-OI-018 revision 4) yield 113 blocks; chaining (#1498, #1499) joined two.
  expect(metadata.items[0].comparisonMatches).toHaveLength(113);
});

/** What does not fit a phone: a control over its neighbor, or an element past the page's or its box's edge. */
const layoutIssues = (page) => page.evaluate(() => {
  const name = (element) => `${element.tagName}.${element.className}#${element.id} ${element.textContent.trim()}`;
  const visible = (selector) => Array.from(document.querySelectorAll(selector)).filter((e) => e.checkVisibility());
  const overlaps = visible('.viewer-actions, .tab-bar, .site-nav').flatMap((parent) => {
    const children = Array.from(parent.children).filter((child) => child.checkVisibility());
    return children.flatMap((left, index) => children.slice(index + 1).filter((right) => {
      const [a, b] = [left.getBoundingClientRect(), right.getBoundingClientRect()];
      return a.left < b.right - 1 && a.right > b.left + 1 && a.top < b.bottom - 1 && a.bottom > b.top + 1;
    }).map((right) => `${name(left)} / ${name(right)}`));
  });
  const { clientWidth, scrollWidth } = document.documentElement;
  const overflowing = visible(
    'h1, h2, h3, p, .action-button, .tab-button, .sample-card, .tutorial-step__title, .tutorial-media img, '
    + '.download-title, .file-title, .command-panel pre'
  ).filter((element) => {
    const { left, right, width } = element.getBoundingClientRect();
    return left < -1 || right > clientWidth + 1 || width > element.parentElement.getBoundingClientRect().width + 1;
  }).map(name);
  return { overlaps, overflowing, pageOverflow: scrollWidth > clientWidth + 1 };
});
const NO_LAYOUT_ISSUES = { overlaps: [], overflowing: [], pageOverflow: false };

test('Gallery pages fit a mobile viewport', async ({ page }) => {
  await page.setViewportSize({ width: 390, height: 844 });
  await open(page, '/gallery/');
  await expect(visibleCards(page)).toHaveCount(examples.length);
  expect(await layoutIssues(page)).toEqual(NO_LAYOUT_ISSUES);

  // The most images, and the longest input file names.
  for (const id of ['hepatoplasmataceae_collinear', 'Vnig_TUMSAT-TG-2018']) {
    await open(page, pagePath(exampleOf(id)));
    for (const section of await sectionsOf(page)) {
      await tabOf(page, section).click();
      await expectOpenSection(page, section);
      if (section === 'Tutorial') {
        for (const image of await page.locator('#Tutorial .tutorial-media img').all()) {
          await image.scrollIntoViewIfNeeded();
          await expect.poll(() => isLoaded(image)).toBe(true);
        }
      }
      expect(await layoutIssues(page), `${id} ${section}`).toEqual(NO_LAYOUT_ISSUES);
    }
  }
});

test('Gallery shows the open example first on a phone, and right of the list on a wide screen', async ({ page }) => {
  const boxes = () => page.evaluate(() => ['#selected-title', '.sample-panel']
    .map((selector) => document.querySelector(selector).getBoundingClientRect().toJSON()));
  await page.setViewportSize({ width: 390, height: 844 });
  await open(page, pagePath(exampleOf('tobacco-chloroplast')));
  await expect(page.locator('#selected-title')).toBeInViewport();
  const [title, list] = await boxes();
  expect(title.bottom).toBeLessThanOrEqual(list.top);
  await page.setViewportSize({ width: 1440, height: 900 });
  const [wideTitle, wideList] = await boxes();
  expect(wideList.right).toBeLessThanOrEqual(wideTitle.left);
});

test.describe('without JavaScript', () => {
  test.use({ javaScriptEnabled: false });

  test('Gallery shows every example and section, and no control that does nothing', async ({ page }) => {
    const [first, second] = examples;
    await open(page, '/gallery/');
    await expect(visibleCards(page)).toHaveCount(examples.length);
    await expect(page.locator('button:visible')).toHaveCount(0);

    await card(page, first).click();
    await expect(page).toHaveURL(`${baseUrl}${pagePath(first)}`);
    const sections = page.locator('.tab-panel');
    await expect(sections).toHaveCount(4);
    for (const section of await sections.all()) await expect(section).toBeVisible();
    await expect(page.locator('button:visible:enabled')).toHaveCount(0);
    await expect(page.locator('iframe:visible')).toHaveCount(0);
    const figure = page.locator('#Preview img');
    await expect(figure).toHaveAttribute('src', `/gallery/previews/${first.id}.png`);
    await expect(figure).toBeVisible();
    await expect.poll(() => isLoaded(figure)).toBe(true);

    // The images are links to their files, and the cards lead on.
    const image = page.locator('#Tutorial .tutorial-media a').first();
    await expect(image).toHaveAttribute('href', await image.locator('img').getAttribute('src') ?? '');
    await card(page, second).click();
    await expect(page).toHaveURL(`${baseUrl}${pagePath(second)}`);
  });

  test('The palettes page sets its notice apart', async ({ page }) => {
    await open(page, '/gallery/palettes/');
    const notice = page.locator('p.noscript');
    await expect(notice).toHaveCSS('color', 'rgb(138, 31, 31)');
    await expect(notice).toHaveCSS('font-weight', '700');
    await expect(notice).toHaveCSS('margin', '18px 24px');
  });
});
