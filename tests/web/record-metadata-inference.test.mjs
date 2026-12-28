import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { gzipSync } from 'node:zlib';

import {
  discoverGffFastaRecords,
  discoverSequenceRecords,
  readAllSequenceRecords,
  formatInferredOrganismStrain,
  extractGenBankMetadata,
  parseSequenceRecordText
} from '../../gbdraw/web/js/services/record-discovery.js';

// gbdraw/core/record_metadata.py owns this inference for the Worker and the
// renderer; record-discovery.js reimplements it for the no-Worker upload path.
// tests/test_record_metadata.py asserts the same table, so the two cannot drift.
const CASES = JSON.parse(
  readFileSync(new URL('../fixtures/record_metadata_inference_cases.json', import.meta.url), 'utf8')
);

test('formatInferredOrganismStrain declines text it cannot read as Python does', () => {
  assert.throws(() => formatInferredOrganismStrain({ organism: 'Bacillus sp. \u00d6deme-1', strain: '', lineage: [] }), /Python reader/);
  assert.throws(() => formatInferredOrganismStrain({ organism: 'Bacillus subtilis', strain: '\u00d6-1', lineage: [] }), /Python reader/);
  // Python's str.strip removes \x1c-\x1f and \x85 from a lineage word and String.trim does not;
  // String.trim removes \ufeff and Python's str.strip does not (OV-1833). Text holding either declines.
  for (const word of ['\u001cBacteria', '\ufeffBacteria']) {
    assert.throws(
      () => formatInferredOrganismStrain({ organism: 'Bacillus subtilis', strain: '', lineage: [word] }),
      /Python reader/
    );
  }
});

test('formatInferredOrganismStrain matches the shared inference table', () => {
  for (const testCase of CASES.definition) {
    const fields = { organism: testCase.organism, strain: testCase.strain, lineage: testCase.lineage ?? [] };
    if (testCase.fastPath === 'declines') {
      assert.throws(() => formatInferredOrganismStrain(fields), /Python reader/, testCase.name);
    } else {
      assert.equal(formatInferredOrganismStrain(fields), testCase.expected, testCase.name);
    }
  }
});

test('extractGenBankMetadata parses organism and strain without automatic subtitles', () => {
  const sampleChunk = `LOCUS       NC_002695            5498578 bp    DNA     circular CON 12-FEB-2021
DEFINITION  Escherichia coli O157:H7 str. Sakai DNA, complete genome.
ACCESSION   NC_002695
VERSION     NC_002695.2
SOURCE      Escherichia coli O157:H7 str. Sakai
  ORGANISM  Escherichia coli O157:H7 str. Sakai
            Bacteria; Pseudomonadati; Pseudomonadota.
FEATURES             Location/Qualifiers
     source          1..5498578
                     /organism="Escherichia coli O157:H7 str. Sakai"
                     /mol_type="genomic DNA"
                     /strain="Sakai"
                     /sub_strain="RIMD 0509952"
                     /serovar="O157:H7"
`;

  const meta = extractGenBankMetadata(sampleChunk);
  assert.equal(meta.organism, 'Escherichia coli O157:H7 str. Sakai');
  assert.equal(meta.strain, 'Sakai');
  assert.equal(meta.inferredDefinition, '<i>Escherichia coli</i> O157:H7 str. Sakai');
  assert.equal(Object.hasOwn(meta, 'inferredSubtitle'), false);
  assert.equal(Object.hasOwn(meta, 'inferredSubtitleFromReplicon'), false);
});

test('extractGenBankMetadata reads /isolate ahead of /strain, like infer_record_source_metadata', () => {
  const chunk = `LOCUS       TEST                 1000 bp    DNA     circular BCT 01-JAN-2020
DEFINITION  Bacillus subtilis genomic DNA.
FEATURES             Location/Qualifiers
     source          1..1000
                     /organism="Bacillus subtilis"
                     /strain="ignored"
                     /isolate="168"
`;
  assert.equal(extractGenBankMetadata(chunk).strain, '168');
});

test('parseSequenceRecordText attaches inferred metadata to all records in multi-record file', () => {
  const multiRecordGenBank = `LOCUS       chr1                 1000 bp    DNA     circular BCT 01-JAN-2020
DEFINITION  Escherichia coli K-12 chromosome, complete genome.
ACCESSION   NC_000001
VERSION     NC_000001.1
FEATURES             Location/Qualifiers
     source          1..1000
                     /organism="Escherichia coli"
                     /strain="K-12"
//
LOCUS       plasmid1              500 bp    DNA     circular BCT 01-JAN-2020
DEFINITION  Escherichia coli K-12 plasmid pTEST, complete sequence.
ACCESSION   NC_000002
VERSION     NC_000002.1
FEATURES             Location/Qualifiers
     source          1..500
                     /organism="Escherichia coli"
                     /strain="K-12"
                     /plasmid="pTEST"
//
`;

  const records = parseSequenceRecordText(multiRecordGenBank, 'genbank');
  assert.equal(records.length, 2);
  assert.equal(records[0].inferredDefinition, '<i>Escherichia coli</i> K-12');

  assert.equal(records[1].inferredDefinition, '<i>Escherichia coli</i> K-12');
  for (const record of records) {
    assert.equal(Object.hasOwn(record, 'inferredSubtitle'), false);
    assert.equal(Object.hasOwn(record, 'inferredSubtitleFromReplicon'), false);
  }
});

// G-D (Web GUI audit 2026-09-30): the upload fast path must return the loader's
// records exactly or decline to the Worker helper. The helper stub answers with
// the loader oracle, so a decline always yields the expected records.
const fixtureFile = ({ name, lines, bom = false }) => {
  const text = `${lines.join('\n')}\n`;
  const bytes = new TextEncoder().encode(text);
  return new File([bom ? new Uint8Array([0xef, 0xbb, 0xbf, ...bytes]) : bytes], name);
};

const projectDiscoveredRecords = (records, format) => records.map((record) => ({
  recordId: record.recordId,
  recordLength: record.recordLength,
  ...(format === 'genbank'
    ? { organism: record.organism || '', inferredDefinition: record.inferredDefinition || '' }
    : {})
}));

const loaderOracleHelper = (testCase, calls) => async (operation, payload) => {
  calls.push({ operation, roles: payload.files.map(({ role }) => role) });
  if (testCase.expected.error) {
    return { result: { error: { code: 'INPUT_INVALID', operation: 'listSequenceRecords', stage: 'helper' } } };
  }
  return {
    result: {
      records: testCase.expected.records.map((record, index) => ({
        selector: `#${index + 1}`,
        record_id: record.recordId,
        record_length: record.recordLength,
        topology: 'unknown',
        organism: record.organism || '',
        inferredDefinition: record.inferredDefinition || ''
      }))
    }
  };
};

const discoverCase = async (testCase) => {
  const calls = [];
  const runHelperOperation = loaderOracleHelper(testCase, calls);
  try {
    const records = testCase.format === 'genbank'
      ? await discoverSequenceRecords({
        file: fixtureFile(testCase.files.source), format: 'genbank', runHelperOperation
      })
      : await discoverGffFastaRecords({
        gffFile: fixtureFile(testCase.files.gff),
        fastaFile: fixtureFile(testCase.files.fasta),
        runHelperOperation
      });
    return { records: projectDiscoveredRecords(records, testCase.format), calls };
  } catch (error) {
    return { error: String(error?.message || error?.code || error), calls };
  }
};

test('record discovery returns the loader records or declines to the Worker', async () => {
  assert.ok(CASES.discovery.length >= 10);
  for (const testCase of CASES.discovery) {
    const observed = await discoverCase(testCase);
    if (testCase.expected.error) {
      assert.equal(Object.hasOwn(observed, 'error'), true, `${testCase.name}: ${JSON.stringify(observed)}`);
      // Only the Worker's loader can report this failure, so the fast path declines.
      assert.equal(observed.calls.length, 1, `${testCase.name}: the fast path declines to the Worker`);
    } else if (testCase.fastPath === 'declines') {
      assert.deepEqual(observed.records, testCase.expected.records, testCase.name);
      assert.equal(observed.calls.length, 1, `${testCase.name}: the fast path declines to the Worker`);
    } else {
      assert.deepEqual(observed.records, testCase.expected.records, testCase.name);
      // An upload whose records the fast path can read does not start the Worker.
      assert.equal(observed.calls.length, 0, `${testCase.name}: answered without the Worker`);
    }
  }
});

// A gzip input past the expanded cap is the same refusal in the browser reader and in Python (PD-OI-116): the
// fast path gives it with the chosen file's name instead of declining to the Worker, which would expand it again.
test('record discovery refuses a gzip input past the expanded cap without the Worker', async () => {
  const cap = 1024 * 1024;
  const gzipFile = (name) => {
    const bytes = Uint8Array.from(gzipSync(Buffer.alloc(cap + 1, 0x41)));
    return { name, size: bytes.byteLength, async arrayBuffer() { return bytes.slice().buffer; }, async text() { return ''; } };
  };
  const calls = [];
  const runHelperOperation = async (operation) => { calls.push(operation); return { result: { records: [] } }; };
  const refused = (inputName) => (error) => {
    assert.deepEqual([error.code, error.context], ['INPUT_UNREADABLE', { reason: 'GZIP_EXPANDED_SIZE', inputName, limit: 1 }]);
    return true;
  };
  globalThis.__GBDRAW_TEST_HOOKS__ = { maxExpandedInputBytes: cap };
  try {
    await assert.rejects(discoverSequenceRecords({ file: gzipFile('big genome.gb.gz'), format: 'genbank', runHelperOperation }),
      refused('big genome.gb.gz'));
    await assert.rejects(readAllSequenceRecords(gzipFile('big.fasta.gz'), 'fasta', runHelperOperation), refused('big.fasta.gz'));
    await assert.rejects(discoverGffFastaRecords({
      gffFile: gzipFile('big.gff.gz'), fastaFile: new File(['>a\nACGT\n'], 'small.fasta'),
      runHelperOperation
    }), refused('big.gff.gz'));
    assert.deepEqual(calls, []);
  } finally {
    delete globalThis.__GBDRAW_TEST_HOOKS__;
  }
});

// A gzip input cut off before its end is refused by the browser reader as Python refuses it (OV-4890), with the
// chosen file's name; the damagedGzip cases of the shared vector (tests/test_gzip_inputs.py reads them too) keep the
// two readers equal. The fast path gives the refusal instead of declining to the Worker, which would read the same
// bytes again.
test('the browser readers refuse a gzip input cut off before its end as Python does, without the Worker', async () => {
  const { checkInputExpansion, expandInputBytes } = await import('../../gbdraw/web/js/services/session-resource-backing.js');
  const calls = [];
  const runHelperOperation = async (operation) => { calls.push(operation); return { result: { records: [] } }; };
  for (const { fixture, format, code, context } of CASES.damagedGzip) {
    const bytes = Uint8Array.from(readFileSync(new URL(`../fixtures/${fixture}`, import.meta.url)));
    const name = context.inputName;
    const file = { name, size: bytes.byteLength, async arrayBuffer() { return bytes.slice().buffer; }, async text() { return ''; } };
    const refused = (error) => {
      assert.deepEqual([error.code, error.stage, error.context], [code, 'read', context], fixture);
      return true;
    };
    await assert.rejects(checkInputExpansion(name, bytes.slice()), refused);
    await assert.rejects(expandInputBytes(name, bytes.slice()), refused);
    await assert.rejects(format === 'fasta'
      ? readAllSequenceRecords(file, 'fasta', runHelperOperation)
      : discoverSequenceRecords({ file, format, runHelperOperation }), refused);
  }
  assert.deepEqual(calls, []);
});

// OV-4936: whole gzip forms of more than one member (the intactGzip cases of the shared vector), which Python reads in
// full. The page reads a BGZF file member by member, with no Worker call, and lists the records Python reads. Node's
// gzip decoder refuses bytes after a member at the close, where data cut off is refused too, so the cases the page
// declines to the Worker ("page": "readOrDeclined") are checked in Chromium (record-display-discovery.playwright.spec.js).
test('record discovery reads a BGZF gzip input member by member as Python reads it, without the Worker', async () => {
  const { checkInputExpansion } = await import('../../gbdraw/web/js/services/session-resource-backing.js');
  const calls = [];
  const runHelperOperation = async (operation) => { calls.push(operation); return { result: { records: [] } }; };
  const read = CASES.intactGzip.filter(({ page }) => page === 'read');
  assert.ok(read.length > 0);
  for (const { fixture, format, records } of read) {
    const bytes = Uint8Array.from(readFileSync(new URL(`../fixtures/${fixture}`, import.meta.url)));
    const name = fixture.split('/').pop();
    const file = { name, size: bytes.byteLength, async arrayBuffer() { return bytes.slice().buffer; }, async text() { return ''; } };
    await checkInputExpansion(name, bytes.slice());
    const found = await discoverSequenceRecords({ file, format, runHelperOperation });
    assert.deepEqual(found.map(({ recordId, recordLength }) => ({ id: recordId, length: recordLength })), records, fixture);
  }
  assert.deepEqual(calls, []);
});
