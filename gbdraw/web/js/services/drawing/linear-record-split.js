// @ts-check
// The one mapping from a Linear card whose file holds several records to the
// record cards it becomes (OV-4710, D-281 (a)). The Python replay of a Session
// 27-30 draws the same records with the same values; both run the shared
// vector tests/fixtures/linear-record-split-vectors.json.
import { createLinearSeq } from './inputs.js';
/** @import { LinearSeq } from './inputs.js' */

/**
 * Whose record values a card holds when it splits.
 * - `load`: the card's own (a loaded or edited card, split at Generate). Its
 *   reverse goes to every record, as gbdraw 0.13.0 reversed every record of
 *   the card; its crop and windows go to its first record.
 * - `upload`: the file was just uploaded into the card, so a crop, reverse, or
 *   window the card held belonged to no record of this file: the records keep
 *   File-level values only (IN-04).
 * @typedef {'load' | 'upload'} LinearCardValuesOrigin
 */

/**
 * A record of the card's file as the record selector names it: `value` is the
 * selector value `buildDisambiguatedRecordEntries` (services/record-options.js)
 * gives it, which the record card stores as its record.
 * @typedef {{ value: string, inferredDefinition?: string }} LinearCardRecordEntry
 */

/**
 * @typedef {object} LinearCardSplit
 * @property {LinearCardValuesOrigin} origin Whose record values the card holds.
 * @property {boolean} namesOfThisFile Whether the card's own name and subtitle were entered for this file; they
 *   become the File's where the File has none (OV-486). They were not when the file replaced another.
 * @property {boolean} inferDefinitions Whether each record takes the definition inferred from its file (an upload).
 */

/**
 * The record cards a Linear card becomes: one per record of its file, in file
 * order, the first keeping the card's uid; or null when the card stays one
 * card (its file holds fewer than two records, or the card names its record).
 * Each record card keeps the card's File-level values (files, depth, LOSAT
 * genetic code, File name and subtitle). The caller places them in the card's row.
 * @param {LinearSeq} card
 * @param {readonly LinearCardRecordEntry[]} records the records of the card's file, in file order
 * @param {LinearCardSplit} split
 * @returns {LinearSeq[] | null}
 */
export const splitLinearCardRecords = (card, records, { origin, namesOfThisFile, inferDefinitions }) => {
  if (records.length < 2 || card.region_record_id) return null;
  const named = namesOfThisFile ? card : null;
  const ownValues = origin === 'load';
  return records.map((record, recordIndex) => createLinearSeq({
    uid: recordIndex === 0 ? card.uid : undefined,
    gb: card.gb,
    gff: card.gff,
    fasta: card.fasta,
    depth: card.depth,
    losat_gencode: card.losat_gencode,
    file_definition: card.file_definition || named?.definition || '',
    file_subtitle: card.file_subtitle || named?.record_subtitle || '',
    inferred_definition: inferDefinitions ? record.inferredDefinition || '' : '',
    region_record_id: record.value,
    region_reverse: ownValues && card.region_reverse,
    ...(ownValues && recordIndex === 0
      ? { region_start: card.region_start, region_end: card.region_end, windows: card.windows }
      : {})
  }));
};
