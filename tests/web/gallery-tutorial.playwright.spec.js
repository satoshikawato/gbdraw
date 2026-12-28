const { test, expect } = require('@playwright/test');
const { createReadStream, existsSync, readFileSync, statSync } = require('node:fs');
const { createServer } = require('node:http');
const { extname, join, normalize, resolve, sep } = require('node:path');
const { gunzipSync } = require('node:zlib');

const repoRoot = resolve(process.env.GBDRAW_REPO || process.cwd());
const webRoot = join(repoRoot, 'gbdraw/web');

const contentTypes = {
  '.css': 'text/css; charset=utf-8',
  '.html': 'text/html; charset=utf-8',
  '.js': 'text/javascript; charset=utf-8',
  '.json': 'application/json; charset=utf-8',
  '.mp4': 'video/mp4',
  '.ogg': 'video/ogg',
  '.png': 'image/png',
  '.svg': 'image/svg+xml',
  '.webm': 'video/webm',
  '.webp': 'image/webp'
};

let server;
let baseUrl;

const readGalleryExamples = () =>
  JSON.parse(readFileSync(join(webRoot, 'gallery/examples.json'), 'utf8'));

const readTutorialJson = (filename) =>
  readFileSync(join(webRoot, 'gallery/tutorials', filename), 'utf8');

const readTutorialWithOperationMedia = () => {
  const tutorial = JSON.parse(readTutorialJson('hepatoplasmataceae_collinear.json'));
  ['manualSteps', 'colorRules', 'postGenerationEdits'].forEach((sectionName) => {
    (tutorial[sectionName] || []).forEach((step) => {
      if (step && typeof step === 'object') delete step.operations;
    });
  });
  tutorial.manualSteps[0].operations = [
    {
      title: 'Select Linear mode',
      body: 'Use Linear mode before adding the five GenBank inputs.',
      media: {
        src: './media/hepatoplasmataceae_collinear/manual-05-01-open-pairwise.webp',
        alt: 'Pairwise Comparisons settings cropped as an operation-level tutorial screenshot.',
        caption: 'Operation-level media uses the same image path as the current tutorial.'
      }
    }
  ];
  return JSON.stringify(tutorial);
};

test.beforeAll(async () => {
  await new Promise((resolveServer, rejectServer) => {
    server = createServer((request, response) => {
      const url = new URL(request.url || '/', 'http://127.0.0.1');
      const requestedPath = normalize(decodeURIComponent(url.pathname)).replace(/^(\.\.(?:\/|\\|$))+/, '');
      const isGalleryViewRoute = /^[/\\]gallery[/\\][^/.]+$/.test(requestedPath);
      const filePath = isGalleryViewRoute
        ? join(webRoot, 'gallery', 'index.html')
        : resolve(webRoot, requestedPath.replace(/^[/\\]+/, ''));
      if (!filePath.startsWith(`${webRoot}${sep}`) && filePath !== webRoot) {
        response.writeHead(403);
        response.end('Forbidden');
        return;
      }

      if (!existsSync(filePath)) {
        response.writeHead(404);
        response.end('Not found');
        return;
      }

      const finalPath = statSync(filePath).isDirectory() ? join(filePath, 'index.html') : filePath;
      if (!existsSync(finalPath)) {
        response.writeHead(404);
        response.end('Not found');
        return;
      }

      response.writeHead(200, {
        'Content-Type': contentTypes[extname(finalPath)] || 'application/octet-stream'
      });
      createReadStream(finalPath).pipe(response);
    });
    server.once('error', rejectServer);
    server.listen(0, '127.0.0.1', () => {
      const address = server.address();
      baseUrl = `http://127.0.0.1:${address.port}`;
      resolveServer();
    });
  });
});

test.afterAll(async () => {
  await new Promise((resolveClose) => server.close(resolveClose));
});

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

test('Gallery routes a sample path and tab hash while preserving Preview defaults', async ({ page }) => {
  await page.goto(`${baseUrl}/gallery/HmmtDNA_basic_circular#Tutorial`, { waitUntil: 'domcontentloaded' });

  const tutorialTab = page.getByRole('tab', { name: 'Tutorial' });
  await expect(tutorialTab).toHaveAttribute('aria-selected', 'true');
  await expect(page.getByRole('tabpanel', { name: 'Tutorial' })).toBeVisible();
  await expect(
    page.getByRole('heading', { name: 'Create your first circular genome figure' })
  ).toBeVisible();
  const tutorialPanel = page.getByRole('tabpanel', { name: 'Tutorial' });
  const finalPreview = tutorialPanel.locator('img[src$="manual-04-01-final-preview.webp"]');
  await expect(finalPreview).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="thumbnails/HmmtDNA_basic_circular.webp"]')).toHaveCount(0);
  await finalPreview.scrollIntoViewIfNeeded();
  await expect.poll(() => finalPreview.evaluate((element) => element.naturalWidth)).toBeGreaterThan(3000);
  await expect(page).toHaveURL(`${baseUrl}/gallery/HmmtDNA_basic_circular#Tutorial`);

  await page.getByRole('tab', { name: 'Command' }).click();
  await expect(page.getByRole('tabpanel', { name: 'Command' })).toBeVisible();
  await expect(page).toHaveURL(`${baseUrl}/gallery/HmmtDNA_basic_circular#Command`);
  await page.reload({ waitUntil: 'domcontentloaded' });
  await expect(page.getByRole('tabpanel', { name: 'Command' })).toBeVisible();

  await page.getByRole('tab', { name: 'Preview' }).click();
  await expect(page.getByRole('tabpanel', { name: 'Preview' })).toBeVisible();
  await expect(page).toHaveURL(`${baseUrl}/gallery/HmmtDNA_basic_circular`);
  await page.reload({ waitUntil: 'domcontentloaded' });
  await expect(page.getByRole('tabpanel', { name: 'Preview' })).toBeVisible();

  await page.goto(`${baseUrl}/gallery/#HmmtDNA_basic_circular`, { waitUntil: 'domcontentloaded' });
  await expect(page.getByRole('tab', { name: 'Preview' })).toHaveAttribute('aria-selected', 'true');
  await expect(page.getByRole('tabpanel', { name: 'Preview' })).toBeVisible();
  await expect(page).toHaveURL(`${baseUrl}/gallery/#HmmtDNA_basic_circular`);
});

test('Lambda tutorial shows how to disable LOSAT with No comparison', async ({ page }) => {
  await page.goto(`${baseUrl}/gallery/#lambda_basic_linear`, { waitUntil: 'domcontentloaded' });
  await page.getByRole('tab', { name: 'Tutorial' }).click();

  const tutorialPanel = page.getByRole('tabpanel', { name: 'Tutorial' });
  await expect(
    tutorialPanel.getByText('Turn off sequence comparisons', { exact: true })
  ).toBeVisible();
  await expect(tutorialPanel.getByText(/Choose No comparison before generating/)).toBeVisible();
  const finalPreview = tutorialPanel.locator('img[src$="manual-05-01-final-preview.webp"]');
  await expect(finalPreview).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="thumbnails/lambda_basic_linear.webp"]')).toHaveCount(0);
  await finalPreview.scrollIntoViewIfNeeded();
  await expect.poll(() => finalPreview.evaluate((element) => element.naturalWidth)).toBeGreaterThan(4000);

  const noComparisonImage = tutorialPanel.locator(
    'img[src$="manual-02-03-no-comparison.webp"]'
  );
  await expect(noComparisonImage).toHaveCount(1);
  await noComparisonImage.scrollIntoViewIfNeeded();
  await expect
    .poll(() => noComparisonImage.evaluate((element) => element.complete && element.naturalWidth > 0))
    .toBe(true);
});

test('Gallery renders the Hepatoplasmataceae tutorial and files panels', async ({ page }) => {
  const pageErrors = [];
  page.on('pageerror', (error) => pageErrors.push(error.message));

  await page.goto(`${baseUrl}/gallery/#hepatoplasmataceae_collinear`, { waitUntil: 'domcontentloaded' });
  await expect(page.locator('#selected-title')).toHaveText('Shared gene order between neighboring genomes (Hepatoplasmataceae)');

  await page.getByRole('tab', { name: 'Tutorial' }).click();
  await expect(
    page.getByRole('heading', { name: 'Show where neighboring Hepatoplasmataceae genomes keep the same gene order' })
  ).toBeVisible();
  await expect(page.getByText('Reproduce the figure')).toBeVisible();
  // Progressive steps: Generate with the defaults, then LOSATP once, identity colors, and the layout (TV-D20).
  await expect(page.getByText('Generate with the defaults')).toBeVisible();
  await expect(page.getByText('Find collinear blocks with LOSATP')).toBeVisible();
  await expect(page.getByText('Color the blocks by identity', { exact: true })).toBeVisible();
  const tutorialPanel = page.getByRole('tabpanel', { name: 'Tutorial' });
  await expect(tutorialPanel.getByRole('heading', { name: 'Quick reproduce' })).toHaveCount(0);
  const mediaImages = tutorialPanel.getByRole('img');
  await expect(mediaImages).toHaveCount(15);
  await expect(mediaImages.first()).toHaveAttribute('src', /manual-01-01-linear-mode\.webp$/);
  await expect(tutorialPanel.locator('img[src$="manual-02-01-upload-row-context.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-02-01-five-file-upload-order.webp"]')).toHaveCount(0);
  for (const name of ['manual-04-01-default-preview', 'manual-05-04-collinear-preview', 'manual-06-02-identity-preview']) {
    await expect(tutorialPanel.locator(`img[src$="${name}.webp"]`)).toHaveCount(1);
  }
  await expect(tutorialPanel.locator('img[src$="manual-07-02-layout-overview.webp"]')).toHaveCount(1);
  const finalPreview = tutorialPanel.locator('img[src$="manual-07-03-collinear-overview.webp"]');
  await expect(finalPreview).toHaveCount(1);
  await finalPreview.scrollIntoViewIfNeeded();
  await expect.poll(() => finalPreview.evaluate((element) => element.naturalWidth)).toBeGreaterThan(4000);
  await expect(tutorialPanel.locator('img[src$="manual-08-01-collinear-block-popup.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="post-01-01-feature-popup.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-06-01-generate.webp"]')).toHaveCount(0);
  for (let idx = 0; idx < await mediaImages.count(); idx += 1) {
    const image = mediaImages.nth(idx);
    await image.scrollIntoViewIfNeeded();
    await expect.poll(() => image.evaluate((element) => element.complete && element.naturalWidth > 0)).toBe(true);
  }

  await page.getByRole('tab', { name: 'Files' }).click();
  const filesPanel = page.getByRole('tabpanel', { name: 'Files' });
  await expect(filesPanel.getByText('AP027078.gb')).toBeVisible();
  await expect(filesPanel.getByText('NZ_CP006932.gb')).toBeVisible();
  // RefSeq re-annotates NZ_CP006932.1 in place: the link names the revision the Session uploads.
  await expect(filesPanel.getByRole('link', { name: 'NCBI Nucleotide revision: NZ_CP006932.1' }))
    .toHaveAttribute('href', /id=NZ_CP006932\.1&sat=60&satkey=39275474$/);
  await expect(filesPanel.getByRole('link', { name: 'Session file (.gbdraw)', exact: true })).toBeVisible();

  expect(pageErrors).toEqual([]);
});

test('Gallery renders the two-species Vibrio multi-record tutorial and media', async ({ page }) => {
  const pageErrors = [];
  page.on('pageerror', (error) => pageErrors.push(error.message));

  await page.goto(`${baseUrl}/gallery/#vibrio-harveyi-group-collinear`, { waitUntil: 'domcontentloaded' });
  await expect(page.locator('#selected-title')).toHaveText(
    'Collinearity analysis of multi-replicon bacterial genomes (Vibrio spp.)'
  );
  // Taxon names in the description are italic, not literal markup.
  await expect(page.locator('#selected-description i').first()).toHaveText('Vibrio');
  await expect(page.locator('#selected-description')).not.toContainText('<i>');

  await page.getByRole('tab', { name: 'Tutorial' }).click();
  const tutorialPanel = page.getByRole('tabpanel', { name: 'Tutorial' });
  await expect(
    tutorialPanel.getByRole('heading', {
      name: 'Collinearity analysis of multi-replicon bacterial genomes (Vibrio spp.)'
    })
  ).toBeVisible();
  await expect(tutorialPanel.locator('.tutorial-summary i').first()).toHaveText('Vibrio');
  // One File at a time with File defaults (D-03); the tables show the text to type, markup included.
  // Progressive previews follow each Generate (D-01).
  await expect(
    tutorialPanel.getByRole('row', { name: /^1 GCF_000196095\.1 <i>Vibrio parahaemolyticus<\/i> RIMD 2210633 NC_004603\.1, NC_004605\.1$/ })
  ).toBeVisible();
  await expect(
    tutorialPanel.getByRole('row', { name: /^2 GCF_000354175\.2 <i>Vibrio alginolyticus<\/i> NBRC 15630 NC_022349\.1, NC_022359\.1$/ })
  ).toBeVisible();
  await expect(tutorialPanel.getByText('Auto hides Accession and Length / Coordinates')).toBeVisible();
  await expect(tutorialPanel.getByRole('row', { name: 'LOSATP mode Collinear blocks' })).toBeVisible();
  await expect(tutorialPanel.getByRole('row', { name: 'Diagonal drift 2' })).toBeVisible();
  await expect(tutorialPanel.getByText('Generate reuses the LOSAT results, so only the drawing changes.')).toBeVisible();
  await expect(
    tutorialPanel.getByRole('row', { name: /NC_022359\.1 product RctB WP_005374502\.1 430,232/ })
  ).toBeVisible();
  await expect(tutorialPanel.getByRole('row', { name: 'Layout Track Layout Above' })).toBeVisible();
  await expect(tutorialPanel.getByRole('row', { name: 'Titles & Record Labels Name / Species style Size 18, Bold' })).toBeVisible();
  await expect(tutorialPanel.getByText('Few blocks cross from chromosome I')).toBeVisible();
  await expect(tutorialPanel.getByText("Check Display start in each record's Record options in its File card.")).toBeVisible();

  const mediaImages = tutorialPanel.getByRole('img');
  await expect(mediaImages).toHaveCount(16);
  for (const name of [
    'manual-02-01-file1-defaults',
    'manual-03-01-file2-defaults',
    'manual-04-01-default-preview',
    'manual-05-05-unrotated-blocks',
    'manual-06-01-search-dnaa',
    'manual-06-02-rotate-start',
    'manual-07-01-search-rctb',
    'manual-08-01-rotated-blocks',
    'manual-09-01-rectangle-features',
    'manual-10-01-collinear-overview'
  ]) {
    await expect(tutorialPanel.locator(`img[src$="vibrio-harveyi-group-collinear/${name}.webp"]`)).toHaveCount(1);
  }
  for (let idx = 0; idx < await mediaImages.count(); idx += 1) {
    const image = mediaImages.nth(idx);
    await image.scrollIntoViewIfNeeded();
    await expect.poll(
      () => image.evaluate((element) => element.complete && element.naturalWidth > 0),
      { timeout: 30_000 }
    ).toBe(true);
  }

  await page.getByRole('tab', { name: 'Files' }).click();
  const filesPanel = page.getByRole('tabpanel', { name: 'Files' });
  await expect(filesPanel.getByText('GCF_000196095.1_ASM19609v1_genomic.gbff')).toBeVisible();
  await expect(filesPanel.getByText('GCF_000354175.2_ASM35417v2_genomic.gbff')).toBeVisible();
  const svgLink = filesPanel.getByRole('link', { name: 'Interactive SVG', exact: true });
  await expect(svgLink).toBeVisible();
  await expect(filesPanel.getByRole('link', { name: 'Session file (.gbdraw)', exact: true })).toBeVisible();
  const sample = readGalleryExamples().find((entry) => entry.id === 'vibrio-harveyi-group-collinear');
  expect(sample?.svgType).toBe('interactive');
  expect(sample?.svg).toBe('./examples/vibrio-harveyi-group-collinear.svg');
  const svgPath = join(webRoot, 'gallery/examples/vibrio-harveyi-group-collinear.svg');
  const svgSource = readFileSync(svgPath, 'utf8');
  expect(svgSource).toContain('gbdraw-interactive-feature-script');
  expect(svgSource).toContain('data-gbdraw-interactive-svg="true"');
  expect(svgSource).toContain('data-encoding="gzip-base64"');
  expect(statSync(svgPath).size).toBeLessThan(40 * 1024 * 1024);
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
  await page.getByRole('tab', { name: 'Preview' }).click();
  await expect(page.locator('#preview-note')).toContainText('JavaScript-enabled');
  await expect(page.locator('#demo-frame')).toHaveAttribute('title', /Interactive gbdraw SVG/);
  const previewFrame = page.frameLocator('#demo-frame');
  await expect(previewFrame.locator('svg[data-gbdraw-interactive-svg="true"]')).toBeVisible({
    timeout: 30_000
  });
  await expect(previewFrame.locator('#gbdraw-viewport-controls')).toBeVisible();

  expect(pageErrors).toEqual([]);
});

test('Gallery renders the Hepatoplasmataceae orthogroup tutorial and media', async ({ page }) => {
  const pageErrors = [];
  page.on('pageerror', (error) => pageErrors.push(error.message));

  await page.goto(`${baseUrl}/gallery/#hepatoplasmataceae_orthogroup`, { waitUntil: 'domcontentloaded' });
  await expect(page.locator('#selected-title')).toHaveText('Protein similarity groups across five genomes (Hepatoplasmataceae)');

  await page.getByRole('tab', { name: 'Tutorial' }).click();
  await expect(
    page.getByRole('heading', { name: 'Group similar proteins across five Hepatoplasmataceae genomes' })
  ).toBeVisible();
  const tutorialPanel = page.getByRole('tabpanel', { name: 'Tutorial' });
  await expect(tutorialPanel.getByRole('row', { name: 'LOSATP mode Similarity groups' })).toBeVisible();
  await expect(
    tutorialPanel.getByText(
      'gbdraw builds its similarity groups from searches across all record pairs, then draws links between adjacent displayed records.'
    )
  ).toBeVisible();
  await expect(tutorialPanel.getByRole('row', { name: 'Min identity (%) 0' })).toBeVisible();
  await expect(page.getByText('gbdraw group ID, display name, and the count of genes and records')).toBeVisible();
  const mediaImages = tutorialPanel.getByRole('img');
  await expect(mediaImages).toHaveCount(11);
  await expect(tutorialPanel.locator('img[src$="manual-02-01-upload-row-context.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-02-01-five-file-upload-order.webp"]')).toHaveCount(0);
  await expect(tutorialPanel.locator('img[src$="manual-05-02-layout-overview.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-07-01-orthogroup-overview.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-08-01-orthogroup-popup.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="post-02-01-feature-popup.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-04-01-orthogroups-mode.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-06-01-generate.webp"]')).toHaveCount(0);
  for (let idx = 0; idx < await mediaImages.count(); idx += 1) {
    const image = mediaImages.nth(idx);
    await image.scrollIntoViewIfNeeded();
    await expect.poll(() => image.evaluate((element) => element.complete && element.naturalWidth > 0)).toBe(true);
  }

  await page.getByRole('tab', { name: 'Files' }).click();
  const filesPanel = page.getByRole('tabpanel', { name: 'Files' });
  await expect(filesPanel.getByText('AP027078.gb')).toBeVisible();
  await expect(filesPanel.getByRole('link', { name: 'Session file (.gbdraw)', exact: true })).toBeVisible();

  expect(pageErrors).toEqual([]);
});

test('Gallery renders the aminoglycoside BGC tutorial and media', async ({ page }) => {
  const pageErrors = [];
  page.on('pageerror', (error) => pageErrors.push(error.message));

  await page.goto(`${baseUrl}/gallery/#BGC0000708-BGC0000713`, { waitUntil: 'domcontentloaded' });
  await expect(page.getByRole('heading', { name: /Aminoglycoside biosynthetic gene clusters/i })).toBeVisible();

  await page.getByRole('tab', { name: 'Tutorial' }).click();
  await expect(
    page.getByRole('heading', { name: 'Compare five aminoglycoside biosynthetic gene clusters' })
  ).toBeVisible();
  const tutorialPanel = page.getByRole('tabpanel', { name: 'Tutorial' });
  await expect(tutorialPanel.getByRole('heading', { name: 'Color rule basics' })).toBeVisible();
  await expect(
    tutorialPanel.getByRole('row', {
      name: 'CDS gene ^dnaA$ #d95f02 DnaA'
    })
  ).toBeVisible();
  await expect(tutorialPanel.getByText(/color the genes by it in the color scheme of the MIBiG website/)).toBeVisible();
  await expect(tutorialPanel.getByRole('columnheader', { name: 'Feature' }).first()).toBeVisible();
  await expect(tutorialPanel.getByRole('columnheader', { name: 'Qualifier' }).first()).toBeVisible();
  await expect(
    tutorialPanel.getByRole('row', {
      name: 'CDS gene_kind biosynthetic$ #d03535 Core biosynthetic genes'
    })
  ).toBeVisible();
  await expect(tutorialPanel.getByRole('row', { name: 'Palette orange' }).first()).toBeVisible();
  await expect(tutorialPanel.getByRole('row', { name: 'Default Colors › CDS feature color #dddddd' })).toBeVisible();
  await expect(tutorialPanel.getByRole('row', { name: 'Min identity (%) 30 (default 0)' })).toBeVisible();
  await expect(
    tutorialPanel.getByRole('row', { name: 'File 5 › Record options › Reverse complement On' })
  ).toBeVisible();
  await expect(tutorialPanel.getByRole('row', { name: 'Layout › Separate Strands Off' }).first()).toBeVisible();
  await expect(
    tutorialPanel.getByRole('row', { name: 'Features › Arrow Geometry › Head Length Ratio 0.64' }).first()
  ).toBeVisible();
  await expect(
    tutorialPanel.getByRole('row', { name: 'Features › Arrow Geometry › Shaft Width Ratio 0.6' }).first()
  ).toBeVisible();
  await expect(
    tutorialPanel.getByRole('row', { name: 'Titles & Record Labels › Accession › Style 20; #7b7c7d' }).first()
  ).toBeVisible();
  await expect(tutorialPanel.getByText('Generate reuses the LOSAT results, so only the drawing changes.')).toBeVisible();
  const bgc0708MibigHref = 'https://mibig.secondarymetabolites.org/repository/BGC0000708.5/BGC0000708.gbk';
  await expect(tutorialPanel.locator(`a[href="${bgc0708MibigHref}"]`)).toHaveText('MIBiG repository');
  const filenameCells = await tutorialPanel.locator('.tutorial-table').evaluateAll((tables) => {
    const cells = tables.flatMap((table) => Array.from(table.querySelectorAll('td')));
    return cells
      .filter((cell) => /^BGC00007\d{2}\.gbk$/.test(cell.textContent.trim()))
      .map((cell) => {
        const range = document.createRange();
        range.selectNodeContents(cell);
        const lineCount = Array.from(range.getClientRects()).filter(
          (rect) => rect.width > 0 && rect.height > 0
        ).length;
        range.detach();
        return {
          text: cell.textContent.trim(),
          overflowWrap: getComputedStyle(cell).overflowWrap,
          lineCount
        };
      });
  });
  expect(filenameCells).toEqual([
    { text: 'BGC0000708.gbk', overflowWrap: 'normal', lineCount: 1 },
    { text: 'BGC0000709.gbk', overflowWrap: 'normal', lineCount: 1 },
    { text: 'BGC0000711.gbk', overflowWrap: 'normal', lineCount: 1 },
    { text: 'BGC0000712.gbk', overflowWrap: 'normal', lineCount: 1 },
    { text: 'BGC0000713.gbk', overflowWrap: 'normal', lineCount: 1 }
  ]);
  const mediaImages = tutorialPanel.getByRole('img');
  await expect(mediaImages).toHaveCount(23);
  // One preview per Generate (steps 4, 5, 6, 9, 10, 11) and after Apply (step 7).
  for (const name of [
    'manual-04-01-preview-defaults.webp',
    'manual-05-03-preview-losatp.webp',
    'manual-06-02-preview-reversed.webp',
    'manual-07-04-preview-aligned.webp',
    'manual-09-02-preview-colors.webp',
    'manual-10-02-preview-labels.webp',
    'manual-11-04-preview-final.webp',
    'manual-02-01-file1-defaults.webp',
    'manual-03-01-file5-defaults.webp',
    'manual-05-02-select-losatp-orthogroups.webp',
    'manual-06-01-reverse-bgc0000713.webp',
    'manual-07-02-anchor-candidates.webp',
    'manual-12-01-orthogroup-popup.webp',
    'manual-08-01-feature-popup.webp'
  ]) {
    await expect(tutorialPanel.locator(`img[src$="${name}"]`)).toHaveCount(1);
  }
  for (const retired of [
    'manual-02-01-record-text-row.webp',
    'manual-03-02-runtime-reproducibility.webp',
    'manual-03-03-first-comparison-boundary.webp',
    'manual-03-04-first-raw-result.webp',
    'manual-04-03-track-layout-middle.webp',
    'manual-06-02-record-labels.webp',
    'manual-08-04-aligned-preview.webp',
    'manual-08-01-specific-rules-all.webp',
    'manual-08-02-preview-colors.webp',
    'manual-09-01-show-labels-first.webp',
    'manual-09-02-preview-labels.webp',
    'manual-10-01-arrow-shaft-width.webp',
    'manual-10-02-scale-style-ruler.webp',
    'manual-10-03-plot-title.webp',
    'manual-10-04-preview-final.webp',
    'manual-11-01-orthogroup-popup.webp',
    'manual-12-01-feature-popup.webp'
  ]) {
    await expect(tutorialPanel.locator(`img[src$="${retired}"]`)).toHaveCount(0);
  }
  for (let idx = 0; idx < await mediaImages.count(); idx += 1) {
    const image = mediaImages.nth(idx);
    await image.scrollIntoViewIfNeeded();
    await expect.poll(() => image.evaluate((element) => element.complete && element.naturalWidth > 0)).toBe(true);
  }

  await page.getByRole('tab', { name: 'Files' }).click();
  const filesPanel = page.getByRole('tabpanel', { name: 'Files' });
  await expect(filesPanel.getByText('BGC0000708.gbk')).toBeVisible();
  await expect(filesPanel.locator(`a[href="${bgc0708MibigHref}"]`)).toHaveText('MIBiG repository');
  await expect(filesPanel.getByText('BGC0000713.gbk')).toBeVisible();
  await expect(filesPanel.getByRole('link', { name: 'Session file (.gbdraw)', exact: true })).toBeVisible();

  expect(pageErrors).toEqual([]);
});

test('Gallery restores the tobacco chloroplast region-annotation example', async ({ page }) => {
  const pageErrors = [];
  page.on('pageerror', (error) => pageErrors.push(error.message));

  await page.goto(`${baseUrl}/gallery/#tobacco-chloroplast`, { waitUntil: 'domcontentloaded' });
  await expect(
    page.getByRole('heading', { name: /Quadripartite structure of a chloroplast genome/i })
  ).toBeVisible();
  const preview = page.frameLocator('#demo-frame');
  await expect(preview.locator('[data-gbdraw-annotation-id="lsc"]')).toHaveCount(1);
  await expect(preview.locator('[data-gbdraw-annotation-id="irb"]')).toHaveCount(1);
  await expect(preview.locator('[data-gbdraw-annotation-id="ssc"]')).toHaveCount(1);
  await expect(preview.locator('[data-gbdraw-annotation-id="ira"]')).toHaveCount(1);
  await expect(preview.locator('[data-gbdraw-annotation-id="irb_tint"]')).toHaveCount(1);

  await page.getByRole('tab', { name: 'Tutorial' }).click();
  const tutorialPanel = page.getByRole('tabpanel', { name: 'Tutorial' });
  await expect(
    tutorialPanel.getByRole('heading', { name: 'Annotate the four regions of a tobacco chloroplast genome' })
  ).toBeVisible();
  await expect(tutorialPanel.getByText('Switch to Circular mode', { exact: true })).toBeVisible();
  await expect(tutorialPanel.getByText('Generate with the defaults', { exact: true })).toBeVisible();
  await expect(tutorialPanel.getByText('Import the four regions and put them on a ring', { exact: true })).toBeVisible();
  await expect(tutorialPanel.getByText('Tint the regions', { exact: true })).toBeVisible();
  await expect(tutorialPanel.getByRole('row', { name: 'Circular Label Placement Radial' })).toBeVisible();
  await expect(
    tutorialPanel.getByRole('row', {
      name: 'plastome_tint Annotations Annotation set: plastome_tint; Annotation placement: overlay; Enabled drawable anchor: features; Annotation layer: underlay; Cover anchor: on; Extend to: gc_content; Show annotation labels: off; Padding: 0'
    })
  ).toBeVisible();
  await expect(
    tutorialPanel.getByRole('row', {
      name: 'plastome_regions Annotations Inside axis 0.65 ×R 20 px Annotation set: plastome_regions; Show annotation labels: on; Overflow: Compress; Padding: 1; Inner and Outer gap: 1'
    })
  ).toBeVisible();
  await expect(tutorialPanel.getByRole('row', { name: 'Multi-Record Canvas Off' })).toBeVisible();
  const tutorialImages = tutorialPanel.getByRole('img');
  await expect(tutorialImages).toHaveCount(17);
  await expect(tutorialPanel.locator('img[src$="thumbnails/tobacco-chloroplast.webp"]')).toHaveCount(0);
  await expect(tutorialPanel.locator('img[src$="manual-03-01-default-preview.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-06-01-region-annotations.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-07-01-custom-track-slots.webp"]')).toHaveCount(1);
  const finalPreview = tutorialPanel.locator('img[src$="manual-08-02-chloroplast-preview.webp"]');
  await expect(finalPreview).toHaveCount(1);
  await finalPreview.scrollIntoViewIfNeeded();
  await expect.poll(() => finalPreview.evaluate((element) => element.naturalWidth)).toBeGreaterThan(3000);
  for (let idx = 0; idx < await tutorialImages.count(); idx += 1) {
    const image = tutorialImages.nth(idx);
    await image.scrollIntoViewIfNeeded();
    await expect.poll(() => image.evaluate((element) => element.complete && element.naturalWidth > 0)).toBe(true);
  }

  await page.getByRole('tab', { name: 'Files' }).click();
  const filesPanel = page.getByRole('tabpanel', { name: 'Files' });
  await expect(filesPanel.getByText('NC_001879.gbk')).toBeVisible();
  await expect(filesPanel.getByText('nicotiana-tabacum-regions-span.tsv')).toBeVisible();
  await expect(filesPanel.getByRole('link', { name: 'Session file (.gbdraw)', exact: true })).toBeVisible();

  expect(pageErrors).toEqual([]);
});

test('Gallery renders the human mitochondrial AT skew tutorial and media', async ({ page }) => {
  const pageErrors = [];
  page.on('pageerror', (error) => pageErrors.push(error.message));

  await page.goto(`${baseUrl}/gallery/#HmmtDNA_ATskew`, { waitUntil: 'domcontentloaded' });
  await expect(page.locator('#selected-title')).toHaveText('Strand composition of the human mitochondrial genome (AT skew)');

  await page.getByRole('tab', { name: 'Tutorial' }).click();
  await expect(
    page.getByRole('heading', { name: 'Add an AT skew ring to the human mitochondrial genome map' })
  ).toBeVisible();
  const tutorialPanel = page.getByRole('tabpanel', { name: 'Tutorial' });
  await expect(tutorialPanel.getByText('Generate with the defaults', { exact: true })).toBeVisible();
  await expect(tutorialPanel.getByText('Build a custom track stack', { exact: true })).toBeVisible();
  await expect(tutorialPanel.getByRole('row', { name: 'Multi-Record Canvas Off' })).toBeVisible();
  await expect(
    tutorialPanel.getByRole('row', {
      name: 'gc_content Dinucleotide content inside Width: 0.1'
    })
  ).toBeVisible();
  await expect(
    tutorialPanel.getByRole('row', {
      name: 'Dinucleotide AT'
    })
  ).toBeVisible();
  await expect(
    tutorialPanel.getByRole('row', {
      name: 'Legend label AT skew'
    })
  ).toBeVisible();
  await expect(tutorialPanel.getByRole('row', { name: 'Stack position Last, after a_skew_2' })).toBeVisible();
  const mediaImages = tutorialPanel.getByRole('img');
  await expect(mediaImages).toHaveCount(17);
  await expect(tutorialPanel.locator('img[src$="manual-03-01-default-preview.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-07-01-middle-template.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-07-02-middle-stack-preview.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-09-02-atskew-preview.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-10-01-feature-popup.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-10-01-feature-popup.webp"]')).toHaveAttribute(
    'alt',
    /highlighted l-rRNA feature/
  );
  const atSkewSlotImage = tutorialPanel.locator('img[src$="manual-08-01-at-skew-slot-context.webp"]');
  const tickTrackImage = tutorialPanel.locator('img[src$="manual-09-01-tick-track-context.webp"]');
  await expect(atSkewSlotImage).toHaveCount(1);
  await expect(tickTrackImage).toHaveCount(1);
  // Tutorial media load lazily: bring each image into view before reading its size.
  await atSkewSlotImage.scrollIntoViewIfNeeded();
  await expect.poll(() => atSkewSlotImage.evaluate((element) => element.naturalHeight)).toBeGreaterThan(1000);
  await tickTrackImage.scrollIntoViewIfNeeded();
  await expect.poll(() => tickTrackImage.evaluate((element) => element.naturalHeight)).toBeGreaterThan(800);
  await expect.poll(() => atSkewSlotImage.evaluate((element) => element.naturalWidth)).toBeLessThanOrEqual(1000);
  await expect.poll(() => tickTrackImage.evaluate((element) => element.naturalWidth)).toBeLessThanOrEqual(1000);
  for (let idx = 0; idx < await mediaImages.count(); idx += 1) {
    const image = mediaImages.nth(idx);
    await image.scrollIntoViewIfNeeded();
    await expect.poll(() => image.evaluate((element) => element.complete && element.naturalWidth > 0)).toBe(true);
  }

  await page.getByRole('tab', { name: 'Files' }).click();
  const filesPanel = page.getByRole('tabpanel', { name: 'Files' });
  await expect(filesPanel.getByText('HmmtDNA.gbk', { exact: true })).toBeVisible();
  await expect(filesPanel.getByRole('link', { name: 'Session file (.gbdraw)', exact: true })).toBeVisible();

  expect(pageErrors).toEqual([]);
});

test('Gallery renders the majanivirus orthogroup tutorial and media', async ({ page }) => {
  const pageErrors = [];
  page.on('pageerror', (error) => pageErrors.push(error.message));

  await page.goto(`${baseUrl}/gallery/#majanivirus_orthogroup`, { waitUntil: 'domcontentloaded' });
  await expect(page.locator('#selected-title')).toHaveText('Protein similarity across nine majanivirus genomes');

  await page.getByRole('tab', { name: 'Tutorial' }).click();
  await expect(
    page.getByRole('heading', { name: 'Link similar proteins across nine majanivirus genomes' })
  ).toBeVisible();
  const tutorialPanel = page.getByRole('tabpanel', { name: 'Tutorial' });
  await expect(
    tutorialPanel.getByRole('row', {
      name: 'LOSATP mode Similarity groups'
    })
  ).toBeVisible();
  await expect(
    tutorialPanel.getByRole('row', {
      name: 'Specific rule CDS product wsv.*-like protein #89d1fa WSSV-like proteins'
    })
  ).toBeVisible();
  await expect(
    tutorialPanel.getByRole('row', {
      name: 'Specific rule CDS product baculoviral IAP repeat-containing protein #ffff00 BIRP'
    })
  ).toBeVisible();
  await expect(tutorialPanel.getByRole('cell', { name: 'unmatched CDS' })).toBeVisible();
  await expect(tutorialPanel.getByText('Treat 32 as a requested maximum')).toBeVisible();
  await expect(
    tutorialPanel.getByRole('row', {
      name: '1 MjeNMV.gb Marsupenaeus japonicus endogenous nimavirus'
    })
  ).toBeVisible();
  const mediaImages = tutorialPanel.getByRole('img');
  await expect(mediaImages).toHaveCount(11);
  await expect(tutorialPanel.locator('img[src$="manual-02-01-upload-row-label-context.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-02-01-nine-file-upload-order.webp"]')).toHaveCount(0);
  await expect(tutorialPanel.locator('img[src$="manual-05-01-record-labels.webp"]')).toHaveCount(0);
  const finalPreview = tutorialPanel.locator('img[src$="manual-07-01-orthogroup-preview.webp"]');
  await expect(finalPreview).toHaveCount(1);
  await finalPreview.scrollIntoViewIfNeeded();
  await expect.poll(() => finalPreview.evaluate((element) => element.naturalWidth)).toBeGreaterThan(4000);
  const finalPreviewSize = await finalPreview.evaluate((element) => ({
    width: element.naturalWidth,
    height: element.naturalHeight
  }));
  expect(finalPreviewSize.width / finalPreviewSize.height).toBeGreaterThan(3.8);
  await expect(tutorialPanel.locator('img[src$="manual-08-01-orthogroup-popup.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-09-01-files-tab.webp"]')).toHaveCount(0);
  await expect(tutorialPanel.locator('img[src$="manual-03-03-thread-threshold-settings.webp"]')).toHaveCount(0);
  await expect(tutorialPanel.locator('img[src$="manual-04-02-legend-position-right.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-03-02-losatp-orthogroups.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-04-03-pairwise-match.webp"]')).toHaveCount(0);
  await expect(tutorialPanel.locator('img[src$="manual-06-01-specific-rules-all.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-06-01-color-rule-wssv-like.webp"]')).toHaveCount(0);
  await expect(tutorialPanel.locator('img[src$="manual-06-02-color-rule-birp.webp"]')).toHaveCount(0);
  await expect(tutorialPanel.locator('img[src$="manual-06-03-color-rule-recombinase.webp"]')).toHaveCount(0);
  for (let idx = 0; idx < await mediaImages.count(); idx += 1) {
    const image = mediaImages.nth(idx);
    await image.scrollIntoViewIfNeeded();
    await expect.poll(() => image.evaluate((element) => element.complete && element.naturalWidth > 0)).toBe(true);
  }

  await page.getByRole('tab', { name: 'Files' }).click();
  const filesPanel = page.getByRole('tabpanel', { name: 'Files' });
  await expect(filesPanel.getByText('MjeNMV.gb')).toBeVisible();
  await expect(filesPanel.getByText('MejoMJNV.gb')).toBeVisible();
  await expect(filesPanel.getByRole('link', { name: 'Session file (.gbdraw)', exact: true })).toBeVisible();

  expect(pageErrors).toEqual([]);
});

test('Gallery renders the Vibrio multi-record tutorial and media', async ({ page }) => {
  const pageErrors = [];
  page.on('pageerror', (error) => pageErrors.push(error.message));

  await page.goto(`${baseUrl}/gallery/#Vnig_TUMSAT-TG-2018`, { waitUntil: 'domcontentloaded' });
  await expect(page.getByRole('heading', { name: /Vibrio nigripulchritudo/i })).toBeVisible();

  await page.getByRole('tab', { name: 'Tutorial' }).click();
  await expect(
    page.getByRole('heading', {
      name: 'Vibrio nigripulchritudo chromosomes and plasmids on one canvas'
    })
  ).toBeVisible();
  const tutorialPanel = page.getByRole('tabpanel', { name: 'Tutorial' });
  await expect(tutorialPanel.getByRole('heading', { name: 'Requirements' })).toHaveCount(0);
  await expect(tutorialPanel.getByRole('heading', { name: 'Color rule basics' })).toHaveCount(0);
  await expect(tutorialPanel.getByRole('heading', { name: 'Color rules' })).toHaveCount(0);
  await expect(tutorialPanel.getByRole('heading', { name: 'Post-generation edits' })).toHaveCount(0);
  await expect(tutorialPanel.getByText('Upload the GenBank file')).toBeVisible();
  await expect(tutorialPanel.getByText('Generate with the defaults')).toBeVisible();
  await expect(tutorialPanel.getByText('Put the plasmids in their own row')).toBeVisible();
  await expect(
    tutorialPanel.getByRole('row', {
      name: 'Record Order, record #3 (pVNTG1) Row 2'
    })
  ).toBeVisible();
  const mediaImages = tutorialPanel.getByRole('img');
  await expect(mediaImages).toHaveCount(10);
  await expect(tutorialPanel.locator('img[src$="manual-03-01-default-preview.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-04-01-record-order.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-04-02-plasmid-row-preview.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-05-02-orchid-preview.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-06-02-multirecord-preview.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src$="manual-07-01-feature-popup.webp"]')).toHaveCount(1);
  await expect(tutorialPanel.locator('img[src*="/post-"]')).toHaveCount(0);
  await expect(tutorialPanel.locator('img[src$="manual-04-02-record-positions.webp"]')).toHaveCount(0);
  for (let idx = 0; idx < await mediaImages.count(); idx += 1) {
    const image = mediaImages.nth(idx);
    await image.scrollIntoViewIfNeeded();
    await expect.poll(() => image.evaluate((element) => element.complete && element.naturalWidth > 0)).toBe(true);
  }

  await page.getByRole('tab', { name: 'Files' }).click();
  const filesPanel = page.getByRole('tabpanel', { name: 'Files' });
  await expect(filesPanel.getByText('GCF_015097735.1_ASM1509773v1_genomic.gbff')).toBeVisible();
  await expect(filesPanel.getByRole('link', { name: 'Session file (.gbdraw)', exact: true })).toBeVisible();

  expect(pageErrors).toEqual([]);
});

test('Gallery keeps command panel usable when a tutorial fetch fails', async ({ page }) => {
  await page.route('**/tutorials/Vnig_TUMSAT-TG-2018.json', (route) =>
    route.fulfill({
      status: 404,
      contentType: 'application/json; charset=utf-8',
      body: '{}'
    })
  );

  await page.goto(`${baseUrl}/gallery/#Vnig_TUMSAT-TG-2018`, { waitUntil: 'domcontentloaded' });
  await expect(page.getByRole('heading', { name: /Vibrio nigripulchritudo/i })).toBeVisible();

  await page.getByRole('tab', { name: 'Tutorial' }).click();
  await expect(page.getByText('Could not load tutorial (404).')).toBeVisible();

  await page.getByRole('tab', { name: 'Command' }).click();
  await expect(page.getByText('gbdraw circular -o Vnig_TUMSAT-TG-2018')).toBeVisible();
});

test('Gallery shows an inline fallback when tutorial media fails to load', async ({ page }) => {
  await page.route('**/media/hepatoplasmataceae_collinear/manual-01-01-linear-mode.webp', (route) =>
    route.fulfill({
      status: 404,
      contentType: 'image/webp',
      body: ''
    })
  );

  await page.goto(`${baseUrl}/gallery/#hepatoplasmataceae_collinear`, { waitUntil: 'domcontentloaded' });
  await page.getByRole('tab', { name: 'Tutorial' }).click();
  await expect(
    page.getByRole('heading', { name: 'Show where neighboring Hepatoplasmataceae genomes keep the same gene order' })
  ).toBeVisible();
  await page.locator('#tutorial-panel .tutorial-media').first().scrollIntoViewIfNeeded();
  await expect(
    page.getByText('Media unavailable: ./media/hepatoplasmataceae_collinear/manual-01-01-linear-mode.webp')
  ).toBeVisible();
  await expect(page.getByText('Reproduce the figure')).toBeVisible();
});

test('Gallery renders operation media and keeps it inside a mobile viewport', async ({ page }) => {
  await page.setViewportSize({ width: 390, height: 844 });
  await page.route('**/tutorials/hepatoplasmataceae_collinear.json', (route) => {
    route.fulfill({
      status: 200,
      contentType: 'application/json; charset=utf-8',
      body: readTutorialWithOperationMedia()
    });
  });

  await page.goto(`${baseUrl}/gallery/#hepatoplasmataceae_collinear`, { waitUntil: 'domcontentloaded' });
  await page.getByRole('tab', { name: 'Tutorial' }).click();

  const operation = page.locator('#tutorial-panel .tutorial-operation').first();
  await expect(operation.getByText('Select Linear mode')).toBeVisible();
  await expect(operation.getByText('Use Linear mode before adding the five GenBank inputs.')).toBeVisible();
  const image = operation.getByRole('img');
  await expect(image).toHaveAttribute('src', /manual-05-01-open-pairwise\.webp$/);
  await expect(
    operation.getByText('Operation-level media uses the same image path as the current tutorial.')
  ).toBeVisible();
  await image.scrollIntoViewIfNeeded();
  await expect.poll(() => image.evaluate((element) => element.complete && element.naturalWidth > 0)).toBe(true);

  const overflow = await image.evaluate((element) => {
    const rect = element.getBoundingClientRect();
    const parentRect = element.parentElement.getBoundingClientRect();
    return rect.width > parentRect.width + 1 || rect.right > document.documentElement.clientWidth + 1;
  });
  expect(overflow).toBe(false);
});

test('Gallery opens tutorial images at natural size in a modal', async ({ page }) => {
  await page.goto(`${baseUrl}/gallery/#BGC0000708-BGC0000713`, { waitUntil: 'domcontentloaded' });
  await page.getByRole('tab', { name: 'Tutorial' }).click();

  const tutorialPanel = page.getByRole('tabpanel', { name: 'Tutorial' });
  const image = tutorialPanel.locator('img[src$="manual-12-01-orthogroup-popup.webp"]');
  await expect(image).toHaveCount(1);
  await image.scrollIntoViewIfNeeded();
  await expect.poll(() => image.evaluate((element) => element.complete && element.naturalWidth > 0)).toBe(true);

  const previewImageSize = await image.evaluate((element) => ({
    naturalHeight: element.naturalHeight,
    naturalWidth: element.naturalWidth
  }));

  await image.click();

  const dialog = page.locator('.tutorial-lightbox');
  await expect(dialog).toHaveAttribute('open', '');
  await expect(dialog.locator(':scope > *')).toHaveCount(1);
  await expect(dialog.locator('.tutorial-lightbox__shell, .tutorial-lightbox__header, .tutorial-lightbox__caption')).toHaveCount(0);
  await expect(dialog.getByRole('button')).toHaveCount(0);

  const fullSizeImage = dialog.getByRole('img');
  await expect(fullSizeImage).toHaveAttribute('src', /manual-12-01-orthogroup-popup\.webp$/);
  await expect.poll(() => fullSizeImage.evaluate((element) => element.complete && element.naturalWidth > 0)).toBe(true);

  const fullSizeImageSize = await fullSizeImage.evaluate((element) => {
    return {
      displayHeight: element.clientHeight,
      displayWidth: element.clientWidth,
      naturalHeight: element.naturalHeight,
      naturalWidth: element.naturalWidth
    };
  });
  expect(fullSizeImageSize.naturalWidth).toBe(previewImageSize.naturalWidth);
  expect(fullSizeImageSize.naturalHeight).toBe(previewImageSize.naturalHeight);
  expect(Math.abs(fullSizeImageSize.displayWidth - previewImageSize.naturalWidth)).toBeLessThanOrEqual(1);
  expect(Math.abs(fullSizeImageSize.displayHeight - previewImageSize.naturalHeight)).toBeLessThanOrEqual(1);

  await fullSizeImage.click();
  await expect(dialog).not.toHaveAttribute('open', '');
});

test('Gallery copy link button copies the selected sample URL', async ({ page }) => {
  await page.addInitScript(() => {
    let copiedText = '';
    Object.defineProperty(window, 'isSecureContext', { value: true, configurable: true });
    Object.defineProperty(navigator, 'clipboard', {
      value: {
        writeText: async (text) => {
          copiedText = String(text);
          window.__copiedGalleryLink = copiedText;
        },
        readText: async () => copiedText
      },
      configurable: true
    });
  });

  await page.goto(`${baseUrl}/gallery/#HmmtDNA_ATskew`, { waitUntil: 'domcontentloaded' });
  await page.getByRole('tab', { name: 'Tutorial' }).click();
  await page.getByRole('button', { name: 'Copy' }).click();

  await expect(page.getByRole('button', { name: 'Copied' })).toBeVisible();
  await expect.poll(() => page.evaluate(() => window.__copiedGalleryLink)).toBe(
    `${baseUrl}/gallery/HmmtDNA_ATskew#Tutorial`
  );
});

test('Gallery uses workflow tags and runnable commands', async ({ page }) => {
  await page.goto(`${baseUrl}/gallery/`, { waitUntil: 'domcontentloaded' });

  const cards = page.locator('.sample-card');
  await expect(cards).toHaveCount(14);
  await expect(cards.nth(0)).not.toContainText('Beginner');
  await expect(cards.nth(0)).not.toContainText('Under 5 min');
  await expect(cards.nth(0).locator('.tag')).toHaveText(['Circular', 'Interactive SVG']);
  await expect(cards.nth(0)).toContainText('Make a first circular map');
  await expect(cards.nth(1)).toContainText('Make a first linear map');

  const tagFilters = page.getByRole('group', { name: 'Filter by tag' });
  await tagFilters.getByRole('button', { name: 'Linear', exact: true }).click();
  await expect(cards).toHaveCount(8);
  await expect(page.locator('#sample-count')).toHaveText('8 of 14 examples');
  await tagFilters.getByRole('button', { name: 'LOSAT', exact: true }).click();
  await expect(cards).toHaveCount(7);
  await expect(page.locator('#sample-count')).toHaveText('7 of 14 examples');
  await expect(cards.locator('.tag-row')).toContainText(Array(7).fill('LOSAT'));
  await tagFilters.getByRole('button', { name: 'Circular', exact: true }).click();
  await expect(cards).toHaveCount(0);
  await expect(page.locator('#no-tag-matches')).toBeVisible();
  await expect(page.locator('#sample-count')).toHaveText('0 of 14 examples');
  await page.getByRole('button', { name: 'Clear', exact: true }).click();
  await expect(cards).toHaveCount(14);
  await expect(page.locator('#sample-count')).toHaveText('14 examples');

  const harveyiCard = page.locator('[data-sample-id="vibrio-harveyi-group-collinear"]');
  await expect(harveyiCard.locator('.tag')).toHaveText([
    'Linear',
    'Multi-record',
    'Collinear groups',
    'LOSAT',
    'Interactive SVG'
  ]);
  await harveyiCard.click();
  await page.locator('#selected-tags').getByRole('button', { name: 'Multi-record' }).click();
  await expect(cards).toHaveCount(4);
  await expect(tagFilters.getByRole('button', { name: 'Multi-record' })).toHaveAttribute(
    'aria-pressed',
    'true'
  );
  await page.getByRole('button', { name: 'Clear', exact: true }).click();
  await page.locator('[data-sample-id="HmmtDNA_basic_circular"]').click();

  await page.getByRole('tab', { name: 'Command' }).click();
  await expect(page.getByText('Runnable', { exact: true })).toBeVisible();
  await expect(page.getByRole('button', { name: 'Copy command' })).toBeEnabled();
  await expect(page.locator('#command-block')).toContainText('-f interactive_svg');

});

test('Gallery tab controls support keyboard navigation', async ({ page }) => {
  await page.goto(`${baseUrl}/gallery/#Vnig_TUMSAT-TG-2018`, { waitUntil: 'domcontentloaded' });

  const previewTab = page.getByRole('tab', { name: 'Preview' });
  const tutorialTab = page.getByRole('tab', { name: 'Tutorial' });
  const commandTab = page.getByRole('tab', { name: 'Command' });
  const filesTab = page.getByRole('tab', { name: 'Files' });

  await previewTab.focus();
  await page.keyboard.press('ArrowRight');
  await expect(tutorialTab).toBeFocused();
  await expect(tutorialTab).toHaveAttribute('aria-selected', 'true');
  await expect(page.getByRole('tabpanel', { name: 'Tutorial' })).toBeVisible();

  await page.keyboard.press('ArrowRight');
  await expect(commandTab).toBeFocused();
  await expect(commandTab).toHaveAttribute('aria-selected', 'true');

  await page.keyboard.press('End');
  await expect(filesTab).toBeFocused();
  await expect(filesTab).toHaveAttribute('aria-selected', 'true');
  await expect(page.locator('#files-panel')).not.toHaveAttribute('hidden', '');
  await expect.poll(() => page.locator('#preview-panel').evaluate((panel) => getComputedStyle(panel).display)).toBe('none');

  await page.keyboard.press('Home');
  await expect(previewTab).toBeFocused();
  await expect(previewTab).toHaveAttribute('aria-selected', 'true');
  await expect.poll(() => page.locator('#files-panel').evaluate((panel) => getComputedStyle(panel).display)).toBe('none');

  await page.keyboard.press('ArrowLeft');
  await expect(filesTab).toBeFocused();
  await expect(filesTab).toHaveAttribute('aria-selected', 'true');
});

test('Gallery tutorial media fits a mobile viewport', async ({ page }) => {
  await page.setViewportSize({ width: 390, height: 844 });
  await page.goto(`${baseUrl}/gallery/#hepatoplasmataceae_collinear`, { waitUntil: 'domcontentloaded' });
  await page.getByRole('tab', { name: 'Tutorial' }).click();

  const mediaImages = page.locator('#tutorial-panel .tutorial-media img');
  await expect(mediaImages).toHaveCount(15);
  await mediaImages.last().scrollIntoViewIfNeeded();
  const overflowingImages = await mediaImages.evaluateAll((images) =>
    images
      .map((image) => {
        const rect = image.getBoundingClientRect();
        const parentRect = image.parentElement.getBoundingClientRect();
        return rect.width > parentRect.width + 1 || rect.right > document.documentElement.clientWidth + 1;
      })
      .filter(Boolean)
  );
  expect(overflowingImages).toEqual([]);
});

test('Gallery respects tutorialStatus draft and planned states', async ({ page }) => {
  let tutorialFetchCount = 0;
  await page.route('**/gallery/examples.json', (route) => {
    const examples = readGalleryExamples().map((entry) => {
      if (entry.id === 'hepatoplasmataceae_collinear') {
        return { ...entry, tutorialStatus: 'planned' };
      }
      if (entry.id === 'Vnig_TUMSAT-TG-2018') {
        return { ...entry, tutorialStatus: 'draft' };
      }
      return entry;
    });
    route.fulfill({
      status: 200,
      contentType: 'application/json; charset=utf-8',
      body: JSON.stringify(examples)
    });
  });
  await page.route('**/tutorials/hepatoplasmataceae_collinear.json', (route) => {
    tutorialFetchCount += 1;
    route.fulfill({
      status: 200,
      contentType: 'application/json; charset=utf-8',
      body: readTutorialJson('hepatoplasmataceae_collinear.json')
    });
  });

  await page.goto(`${baseUrl}/gallery/#hepatoplasmataceae_collinear`, { waitUntil: 'domcontentloaded' });
  await page.getByRole('tab', { name: 'Tutorial' }).click();
  await expect(page.getByRole('heading', { name: 'Tutorial planned' })).toBeVisible();
  await expect(page.getByText('A step-by-step web tutorial is not available')).toBeVisible();
  expect(tutorialFetchCount).toBe(0);

  await page.locator('[data-sample-id="Vnig_TUMSAT-TG-2018"]').click();
  await expect(page.getByRole('heading', { name: 'Tutorial draft' })).toBeVisible();
  await expect(page.getByText('not published in the public Gallery yet')).toBeVisible();
});

test('Gallery can preview draft tutorials when explicitly enabled', async ({ page }) => {
  await page.route('**/gallery/examples.json', (route) => {
    const examples = readGalleryExamples().map((entry) =>
      entry.id === 'Vnig_TUMSAT-TG-2018' ? { ...entry, tutorialStatus: 'draft' } : entry
    );
    route.fulfill({
      status: 200,
      contentType: 'application/json; charset=utf-8',
      body: JSON.stringify(examples)
    });
  });

  await page.goto(`${baseUrl}/gallery/?showDraftTutorials=1#Vnig_TUMSAT-TG-2018`, {
    waitUntil: 'domcontentloaded'
  });
  await page.getByRole('tab', { name: 'Tutorial' }).click();
  await expect(
    page.getByRole('heading', {
      name: 'Vibrio nigripulchritudo chromosomes and plasmids on one canvas'
    })
  ).toBeVisible();
});

test('Gallery ignores stale tutorial fetch results after sample changes', async ({ page }) => {
  let releaseCollinearTutorial;
  let resolveCollinearRequestFinished;
  const collinearRequestStarted = new Promise((resolveStarted) => {
    page.route('**/tutorials/hepatoplasmataceae_collinear.json', async (route) => {
      resolveStarted();
      await new Promise((resolveRelease) => {
        releaseCollinearTutorial = resolveRelease;
      });
      await route.fulfill({
        status: 200,
        contentType: 'application/json; charset=utf-8',
        body: readTutorialJson('hepatoplasmataceae_collinear.json')
      });
      resolveCollinearRequestFinished();
    });
  });
  const collinearRequestFinished = new Promise((resolveFinished) => {
    resolveCollinearRequestFinished = resolveFinished;
  });

  await page.goto(`${baseUrl}/gallery/#hepatoplasmataceae_collinear`, { waitUntil: 'domcontentloaded' });
  await page.getByRole('tab', { name: 'Tutorial' }).click();
  await collinearRequestStarted;
  await expect(page.getByText('Loading tutorial for')).toBeVisible();

  await page.locator('[data-sample-id="Vnig_TUMSAT-TG-2018"]').click();
  const tutorialPanel = page.getByRole('tabpanel', { name: 'Tutorial' });
  await expect(
    tutorialPanel.getByRole('heading', {
      name: 'Vibrio nigripulchritudo chromosomes and plasmids on one canvas'
    })
  ).toBeVisible();

  releaseCollinearTutorial();
  await collinearRequestFinished;
  await expect(
    tutorialPanel.getByRole('heading', {
      name: 'Vibrio nigripulchritudo chromosomes and plasmids on one canvas'
    })
  ).toBeVisible();
  await expect(
    tutorialPanel.getByRole('heading', {
      name: 'Show where neighboring Hepatoplasmataceae genomes keep the same gene order'
    })
  ).toHaveCount(0);
});

test('Gallery mobile controls and tutorial text do not overlap or overflow', async ({ page }) => {
  await page.setViewportSize({ width: 390, height: 844 });
  await page.goto(`${baseUrl}/gallery/#Vnig_TUMSAT-TG-2018`, { waitUntil: 'domcontentloaded' });
  await page.getByRole('tab', { name: 'Tutorial' }).click();
  await expect(
    page.getByRole('heading', {
      name: 'Vibrio nigripulchritudo chromosomes and plasmids on one canvas'
    })
  ).toBeVisible();

  const layoutIssues = await page.evaluate(() => {
    const overlaps = [];
    const checkedParents = ['.viewer-actions', '.tab-bar'];
    checkedParents.forEach((selector) => {
      const parent = document.querySelector(selector);
      if (!parent) return;
      const children = Array.from(parent.children).filter((child) => !child.hidden);
      for (let leftIndex = 0; leftIndex < children.length; leftIndex += 1) {
        for (let rightIndex = leftIndex + 1; rightIndex < children.length; rightIndex += 1) {
          const leftRect = children[leftIndex].getBoundingClientRect();
          const rightRect = children[rightIndex].getBoundingClientRect();
          const hasOverlap =
            leftRect.left < rightRect.right - 1 &&
            leftRect.right > rightRect.left + 1 &&
            leftRect.top < rightRect.bottom - 1 &&
            leftRect.bottom > rightRect.top + 1;
          if (hasOverlap) {
            overlaps.push(`${selector}: ${children[leftIndex].textContent} / ${children[rightIndex].textContent}`);
          }
        }
      }
    });

    const viewportWidth = document.documentElement.clientWidth;
    const overflowing = Array.from(
      document.querySelectorAll(
        '.viewer-actions .action-button, .tab-button, #selected-title, .tutorial-step__title, .tutorial-step__body, .download-title, .file-title'
      )
    )
      .map((element) => {
        const rect = element.getBoundingClientRect();
        return rect.left < -1 || rect.right > viewportWidth + 1
          ? `${element.tagName.toLowerCase()}.${element.className || element.id}`
          : '';
      })
      .filter(Boolean);

    return {
      overlaps,
      overflowing,
      documentOverflow:
        document.documentElement.scrollWidth > document.documentElement.clientWidth + 1
    };
  });

  expect(layoutIssues).toEqual({
    overlaps: [],
    overflowing: [],
    documentOverflow: false
  });
});
