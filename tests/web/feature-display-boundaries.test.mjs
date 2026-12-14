import assert from 'node:assert/strict';
import test from 'node:test';
import { mkdir, readFile, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { makeTempDir } from './helpers/temp-dir.cjs';

const tempDir = await makeTempDir('gbdraw-feature-display-boundaries-');
await writeFile(join(tempDir, 'package.json'), '{"type":"module"}\n', 'utf8');
await mkdir(join(tempDir, 'services'));
await mkdir(join(tempDir, 'utils'));
await mkdir(join(tempDir, 'contracts'));
for (const path of [
  'services/feature-utils.js',
  'services/feature-sequence-fasta.js',
  'utils/optional-positive-number.js',
  'utils/error-normalization.js',
  // error-normalization.js writes its selector forms with the selector syntax owner.
  'utils/selector-syntax.js',
  // error-normalization.js lists the items of a list that leaves some out with this leaf.
  'utils/limited-list.js',
  // feature-utils.js and error-normalization.js write numbers with numberText.
  'utils/i18n.js',
  // error-normalization.js reads Python's figure length units from the generated mode profiles,
  // and the Session file refusals from the generated persisted contracts.
  'mode-profiles.generated.js',
  'contracts/schema.generated.js'
]) {
  await writeFile(join(tempDir, path), await readFile(`gbdraw/web/js/${path}`, 'utf8'), 'utf8');
}

const { buildFeatureSequenceFastas: buildFastas } = await import(
  pathToFileURL(join(tempDir, 'services', 'feature-sequence-fasta.js'))
);
// The cases name a feature's sequences beside its fields; the builder takes them as Python's reply (D5).
const buildFeatureSequenceFastas = ({ nucleotide_sequence = '', amino_acid_sequence = '', ...feature }) => buildFastas(
  feature, { nucleotideSequence: nucleotide_sequence, aminoAcidSequence: amino_acid_sequence }
);
const { getFeatureCaption } = await import(
  pathToFileURL(join(tempDir, 'services', 'feature-utils.js'))
);

const runtimeHandle = `h_${'a'.repeat(26)}`;
const featureAnalysisId = `f_${'b'.repeat(64)}`;
const unsupportedHistoricalTransportId = `record@instance|alias~f_${'c'.repeat(64)}`;
const legacyId = 'p_r_old_0_9_1_deadbeefdead';
const generatedId = 'gbd_r0001_cds000001';

test('FASTA uses NCBI-style coordinates, identifiers, and wrapping', () => {
  const fasta = buildFeatureSequenceFastas({
    record_id: 'NC_000001.1',
    start: 0,
    end: 9,
    strand: '+',
    organism: 'Example organism',
    qualifiers: {
      product: ['example protein'],
      protein_id: ['WP_000001.1'],
      locus_tag: ['ABC_0001']
    },
    nucleotide_sequence: 'ATGAAATAA',
    amino_acid_sequence: 'MK'
  });
  assert.equal(
    fasta.nucleotideFasta,
    '>NC_000001.1:1-9 example protein [Example organism]\nATGAAATAA'
  );
  assert.equal(
    fasta.aminoAcidFasta,
    '>WP_000001.1 example protein [Example organism]\nMK'
  );

  const fallback = buildFeatureSequenceFastas({
    record_id: 'seq1',
    start: 0,
    end: 6,
    strand: '-',
    qualifiers: { locus_tag: ['LOC_1'], product: ['fallback protein'] },
    nucleotide_sequence: 'ATGAAA',
    amino_acid_sequence: 'M'.repeat(61)
  });
  assert.equal(fallback.nucleotideFasta, '>seq1:c6-1 fallback protein\nATGAAA');
  assert.match(fallback.aminoAcidFasta, /^>LOC_1 fallback protein\n/);
  assert.match(fallback.aminoAcidFasta, /M{60}\nM$/);
});

// OV-968: a null or blank start or end is missing, not 0: the header names
// no coordinates for that part (the record ID and `feature`, when nothing else).
test('FASTA headers read a missing location bound as missing', () => {
  const header = (feature) => buildFeatureSequenceFastas({
    record_id: 'rec', strand: '+', nucleotide_sequence: 'ACGT', ...feature
  }).nucleotideFasta.split('\n')[0];
  for (const missing of [null, '', '  ']) {
    assert.equal(header({ location_parts: [{ start: missing, end: 20, strand: '+' }] }), '>rec:feature', JSON.stringify(missing));
    assert.equal(header({ start: missing, end: 20 }), '>rec:feature', JSON.stringify(missing));
    assert.equal(
      header({ location_parts: [{ start: missing, end: 20 }, { start: 30, end: 40 }] }),
      '>rec:31-40',
      JSON.stringify(missing)
    );
  }
  assert.equal(header({ location_parts: [{ start: 0, end: 20, strand: '+' }] }), '>rec:1-20');
});

test('protein FASTA skips internal IDs and uses biological aliases', () => {
  const { aminoAcidFasta } = buildFeatureSequenceFastas({
    record_id: 'record-a',
    start: 0,
    end: 9,
    strand: '+',
    source_protein_id: '',
    protein_id: runtimeHandle,
    locus_tag: 'LOCUS_SAFE',
    amino_acid_sequence: 'MPEPTIDE'
  });
  assert.match(aminoAcidFasta, /^>LOCUS_SAFE\b/);
  assert.doesNotMatch(aminoAcidFasta, /h_[a-z2-7]{26}/);

  for (const proteinId of [
    runtimeHandle,
    featureAnalysisId,
    unsupportedHistoricalTransportId,
    legacyId,
    generatedId
  ]) {
    const fasta = buildFeatureSequenceFastas({
      protein_id: proteinId,
      locus_tag: 'BIOLOGICAL_ALIAS',
      amino_acid_sequence: 'MK'
    }).aminoAcidFasta;
    assert.match(fasta, /^>BIOLOGICAL_ALIAS\b/);
    assert.doesNotMatch(fasta, new RegExp(proteinId.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')));
  }
});

test('feature captions ignore internal labels and use safe fallbacks', () => {
  for (const label of [
    runtimeHandle,
    featureAnalysisId,
    unsupportedHistoricalTransportId,
    legacyId,
    generatedId
  ]) {
    assert.equal(getFeatureCaption({
      label,
      product: 'safe product',
      type: 'CDS',
      start: 0,
      end: 9
    }), 'safe product');
  }

  assert.equal(getFeatureCaption({
    label: generatedId,
    type: 'CDS',
    start: 0,
    end: 9
  }), 'CDS at 1..9');
  assert.equal(getFeatureCaption({
    label: featureAnalysisId,
    displayLabel: runtimeHandle,
    locus_tag: 'LOCUS_CAPTION_SAFE'
  }), 'LOCUS_CAPTION_SAFE');
  assert.equal(getFeatureCaption({
    product: runtimeHandle,
    gene: unsupportedHistoricalTransportId,
    locus_tag: 'LOCUS_AFTER_INTERNAL_PRODUCT'
  }), 'LOCUS_AFTER_INTERNAL_PRODUCT');
});

// GX-10: start is 0-based; the fallback caption writes the 1-based INSDC range
// of formatFeatureLocation (without the strand), joins split locations and
// prefers Python's location_parts[].display.
test('the fallback feature caption uses the 1-based location', () => {
  assert.equal(getFeatureCaption({ type: 'tRNA', start: 576, end: 647, strand: '+' }), 'tRNA at 577..647');
  assert.equal(getFeatureCaption({
    type: 'CDS',
    start: 90,
    end: 400,
    location_parts: [{ start: 90, end: 120 }, { start: 300, end: 400 }]
  }), 'CDS at 91..120, 301..400');
  assert.equal(getFeatureCaption({
    type: 'CDS',
    start: 0,
    end: 9,
    location_parts: [{ start: 0, end: 9, display: 'complement(1..9)' }]
  }), 'CDS at complement(1..9)');
});

test('FASTA descriptions skip internal metadata and retain safe later candidates', () => {
  const safeFallback = buildFeatureSequenceFastas({
    source_protein_id: 'WP_SAFE_DESCRIPTION.1',
    product: runtimeHandle,
    protein: featureAnalysisId,
    gene: unsupportedHistoricalTransportId,
    locus_tag: 'LOCUS_DESCRIPTION_SAFE',
    amino_acid_sequence: 'MK'
  }).aminoAcidFasta;
  assert.match(
    safeFallback,
    /^>WP_SAFE_DESCRIPTION\.1 LOCUS_DESCRIPTION_SAFE\n/
  );
  assert.doesNotMatch(safeFallback, /(?:h_[a-z2-7]{26}|f_[0-9a-f]{64}|~f_)/);

  const internalOnly = buildFeatureSequenceFastas({
    source_protein_id: 'WP_SAFE_HEADER.1',
    product: runtimeHandle,
    protein: featureAnalysisId,
    gene: unsupportedHistoricalTransportId,
    locus_tag: legacyId,
    name: generatedId,
    amino_acid_sequence: 'MK'
  }).aminoAcidFasta;
  assert.equal(internalOnly, '>WP_SAFE_HEADER.1\nMK');
});
