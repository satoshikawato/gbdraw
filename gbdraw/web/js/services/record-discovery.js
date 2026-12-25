// @ts-check
import {
  DIAGRAM_HELPER_OPERATIONS,
  runDiagramHelperOperation
} from './diagram-generation.js';
import { genbankHeaderIds, scanGenBankHeader } from './genbank-header.js';
import { pythonStrip } from '../utils/python-spaces.js';
import { ORGANISM_NAME_RULE, STORED_FILE_DEFAULT_NAME } from '../contracts/schema.generated.js';
import { sha256Hex, textToBytes } from './byte-utils.js';
import { diagnosticError } from '../utils/error-normalization.js';
import { readRingScales } from './linear-units.js';
import {
  circularInputComplete, circularSourceInputs, inputSourceFiles, inputTypeOfSourceKind, inputTypeSpec, storedRecordSourceResourceIds
} from './input-types.js';
import {
  continuedRecordPairs, drawnRecordIdentities, recordIdentity, recordKeyMoves, recordSelectorNumber, requestRecordCard,
  resliceCardRows
} from './record-draw-selection.js';
import { storedOneRecordIdKey, storedRecordIdOf } from './stored-leaf-readings.js';
import { buildDisambiguatedRecordEntries, recordOrderSelector } from './record-options.js';
import {
  adoptCurrentSessionResources, adoptedSessionResourceDescriptor, createSessionResourceFileView,
  matchesSessionResourceDescriptor, sessionResourceReadOwner, sessionResourceSource
} from './session-resource-backing.js';
import { isRecordMajorDepthFileMatrix } from './depth-track-state.js';
import {
  bytesToText,
  getSessionResourceSource,
  helperInputFile,
  holdReadBytes,
  readFileBytes
} from './file-content-cache.js';

import { isInputExpansionRefusal } from './session-resource-backing.js';
import { committedResourceReadNameMap } from './loaded-resource-names.js';
import { recordStructuralMetric } from './runtime-test-hooks.js';
/** @import { FileLike, RawSessionResourceDescriptor, SessionResourceTable } from './session-resource-backing.js' */
/** @import { IdentityRequestRecord, RecordIdentitySources, RecordSourceEntry } from './record-draw-selection.js' */
/** @import { GenerationPayload } from './diagram-generation.js' */
/** @import { CanonicalRecord } from '../contracts/request.generated.js' */
/** @import { RingGenomeFileLengths, RingGenomeInput, RingGenomeScales } from '../contracts/card-windows.generated.js' */
/** @import { InputFileRef } from './history-files.js' */
/** @import { GenBankHeader } from './genbank-header.js' */
/** @import { UserFacingError } from '../utils/error-normalization.js' */
/** @import { InputTypeSpec } from './input-types.js' */
/** @import { UnreadStoredRecord } from './stored-leaf-readings.js' */
/** @import { CircularCardMark, CircularSource, DrawingInputFiles } from './drawing/inputs.js' */

/**
 * One Circular source card as the record catalog read it: its uid, the files
 * it was read from, and the reader's error for it ('' when it read).
 * @typedef {object} CircularSourceDiscovery
 * @property {string} uid
 * @property {InputFileRef | null} primaryFile
 * @property {InputFileRef | null} pairedFile
 * @property {UserFacingError | ''} error
 */
/**
 * The record catalog of the Circular source cards: whose files it was read
 * from (`inputType`, `sources`, in drawing order), and how reading went. A card
 * whose read failed makes the catalog's status 'error' with that card's error;
 * the other cards' records still list (`circularRecordList`).
 * @typedef {object} CircularRecordDiscovery
 * @property {'idle' | 'loading' | 'deferred' | 'ready' | 'error'} status
 * @property {UserFacingError | ''} error The first failed card's error, or '' when there is none.
 * @property {'' | 'gb' | 'gff' | 'fasta'} inputType
 * @property {CircularSourceDiscovery[]} sources
 */
/**
 * One record of the Circular record list (`circularRecordList`): the card it is
 * in (`uid`), its 1-based position in that card's file (`k`, whose selector is
 * `#k`), and its identity (`uid:k`, or `uid` for a file of one record), the key
 * its rows, its OFF state, the Record select and the Record Order name it by.
 * @typedef {object} CircularListRecord
 * @property {string} uid
 * @property {number} k
 * @property {string} identity
 * @property {string} selector
 * @property {string} record_id
 * @property {number | null} record_length
 * @property {string} detectedTopology
 */

/**
 * One record as a reader or the Worker reports it: Python names (`record_id`,
 * `record_length`, `topology`) or the names `normalizeSequenceRecords` returns.
 * @typedef {{
 *   selector?: unknown, record_id?: unknown, recordId?: unknown,
 *   record_length?: unknown, recordLength?: unknown,
 *   topology?: string, detectedTopology?: string,
 *   organism?: unknown, strain?: unknown,
 *   inferredDefinition?: unknown, inferred_definition?: unknown
 * }} SequenceRecordEntry
 */

/**
 * An unvalidated record-list response: `normalizeSequenceRecords` checks it.
 * @typedef {{ error?: unknown, records?: (SequenceRecordEntry | null | undefined)[] }} SequenceRecordsPayload
 */

/**
 * @typedef {{
 *   selector: string, recordId: string, recordLength: number | null, detectedTopology: string,
 *   organism?: string, strain?: string, inferredDefinition?: string
 * }} SequenceRecord
 */

/** @import { WorkerInputFile } from './diagram-worker-protocol.js' */

/**
 * The Worker helper call: `runDiagramHelperOperation` answers it.
 * @template Result
 * @typedef {(
 *   operation: string, payload: { format?: string, files: WorkerInputFile[] }
 * ) => Promise<{ result?: Result }>} HelperOperationRunner
 */

// A discovery error the reader reported for the source bytes is final for that
// exact source instance: reading the same files again returns it again, so a
// refresh or Generate reuses it. A Worker start-up, staging, transport, Cancel,
// or unclassified (UNKNOWN) failure is not a property of the bytes and reads again.
/** @param {UserFacingError | string | null | undefined} error The stored error, or '' when there is none. */
export const discoveryErrorIsFinal = (error) => typeof error === 'object' && error !== null
  && Boolean(error.code) && error.code !== 'UNKNOWN' && error.stage === 'helper';

/**
 * The members of a drawing that `circularDiscoveryForInput` reads (its inputs
 * slice); the record list passes through.
 * @template Entry
 * @typedef {{
 *   inputType: { value: string },
 *   circularSources: readonly Readonly<CircularSource>[],
 *   circularRecordDiscovery: CircularRecordDiscovery,
 *   circularRecordList: { value: Entry[] }
 * }} CircularDiscoveryDrawing
 */

/**
 * Whether a catalog was read from these cards, in this order, with these files.
 * @param {readonly CircularSourceDiscovery[]} read
 * @param {readonly { uid: string, primaryFile: InputFileRef | null, pairedFile: InputFileRef | null }[]} inputs
 */
export const circularDiscoveryReadFrom = (read, inputs) => read.length === inputs.length
  && read.every((source, index) => source.uid === inputs[index].uid
    && source.primaryFile === inputs[index].primaryFile && source.pairedFile === inputs[index].pairedFile);

/**
 * A catalog is current only for the exact active source cards and input type.
 * `failedSources`: the uids of the cards whose read failed; the records of the
 * others list while one failed.
 * @template Entry
 * @param {CircularDiscoveryDrawing<Entry>} drawing
 */
export const circularDiscoveryForInput = (drawing) => {
  const inputType = drawing.inputType.value;
  const inputs = circularSourceInputs(inputType, drawing.circularSources);
  const hasInput = circularInputComplete(inputs);
  const discovery = drawing.circularRecordDiscovery;
  const current = discovery.inputType === inputType && circularDiscoveryReadFrom(discovery.sources, inputs);
  return {
    hasInput, current, inputs, inputType,
    status: hasInput ? (current ? discovery.status : 'deferred') : 'idle',
    error: current ? discovery.error : '',
    failedSources: current ? discovery.sources.filter((source) => source.error).map((source) => source.uid) : [],
    records: current && (discovery.status === 'ready' || discovery.status === 'error') ? drawing.circularRecordList.value : []
  };
};

/** @param {unknown} value */
const normalizeRecordLength = (value) => {
  const numeric = Number(value);
  return Number.isInteger(numeric) && numeric > 0 ? numeric : null;
};

/** @param {string} subject @returns {never} */
const declineToPythonReader = (subject) => {
  throw new Error(`${subject} needs the Python reader.`);
};

// The Auto organism name: this fast path runs the steps of split_organism_lines
// (gbdraw/core/record_metadata.py) on the word lists and patterns that
// tools/generate_web_contracts.py writes from it (ORGANISM_NAME_RULE), so the
// Linear Auto definition needs no Worker. tools/twins.json registers this twin;
// tests/web/record-metadata-inference.test.mjs and tests/test_record_metadata.py
// share one vector table so the two cannot drift. The fast path decides no rule
// of its own: Python's string and pattern rules equal the browser's only for
// printable ASCII text and the hybrid sign (BROWSER_EQUAL_TEXT), and text with
// markup characters is left to the Python rule, so both decline to the Worker (R4).
/** @typedef {{ source: string, flags: string }} NamePattern */
/** @typedef {keyof typeof ORGANISM_NAME_RULE.aboveGenus} NomenclatureCode A code split_organism_lines reads endings for. */
/** @param {NamePattern} pattern */
const searchPattern = ({ source, flags }) => new RegExp(source, flags);
/** @param {NamePattern} pattern Python's `match`: anchored at the start. */
const matchPattern = ({ source, flags }) => new RegExp(`^(?:${source})`, flags);
/** @param {NamePattern} pattern Python's `fullmatch`. */
const fullPattern = ({ source, flags }) => new RegExp(`^(?:${source})$`, flags);
const NAME = Object.freeze({
  nonOrganismNames: new Set(ORGANISM_NAME_RULE.nonOrganismNames),
  candidatusPrefix: matchPattern(ORGANISM_NAME_RULE.candidatusPrefix),
  candidatusMark: ORGANISM_NAME_RULE.candidatusMark,
  hasLetter: searchPattern(ORGANISM_NAME_RULE.hasLetter),
  nonOrganismStart: matchPattern(ORGANISM_NAME_RULE.nonOrganismStart),
  sequenceWords: new Set(ORGANISM_NAME_RULE.sequenceWords),
  virusWord: searchPattern(ORGANISM_NAME_RULE.virusWord),
  virusAcronym: fullPattern(ORGANISM_NAME_RULE.virusAcronym),
  ictvGenus: fullPattern(ORGANISM_NAME_RULE.ictvGenus),
  cellularLineages: new Set(ORGANISM_NAME_RULE.cellularLineages),
  virusLineage: ORGANISM_NAME_RULE.virusLineage,
  hybrid: searchPattern(ORGANISM_NAME_RULE.hybrid),
  genus: fullPattern(ORGANISM_NAME_RULE.genus),
  bracketedGenus: fullPattern(ORGANISM_NAME_RULE.bracketedGenus),
  hyphenGenus: fullPattern(ORGANISM_NAME_RULE.hyphenGenus),
  hyphenGenusCode: ORGANISM_NAME_RULE.hyphenGenusCode,
  codeLineages: new Map(Object.entries(ORGANISM_NAME_RULE.codeLineages)),
  anyCode: ORGANISM_NAME_RULE.anyCode,
  aboveGenus: Object.fromEntries(
    Object.entries(ORGANISM_NAME_RULE.aboveGenus).map(([code, pattern]) => [code, fullPattern(pattern)])
  ),
  italicAboveGenus: new Map(
    Object.entries(ORGANISM_NAME_RULE.italicAboveGenus).map(([code, pattern]) => [code, fullPattern(pattern)])
  ),
  placeholderPrefix: ORGANISM_NAME_RULE.placeholderPrefix,
  hybridSigns: new Set(ORGANISM_NAME_RULE.hybridSigns),
  joinedHybridSign: ORGANISM_NAME_RULE.joinedHybridSign,
  parentStart: matchPattern(ORGANISM_NAME_RULE.parentStart),
  epithet: fullPattern(ORGANISM_NAME_RULE.epithet),
  unnamedSpecies: ORGANISM_NAME_RULE.unnamedSpecies,
  unnamedHostWords: new Set(ORGANISM_NAME_RULE.unnamedHostWords),
  homonymStart: ORGANISM_NAME_RULE.homonymStart,
  formaSpecialis: ORGANISM_NAME_RULE.formaSpecialis,
  wordStrip: ORGANISM_NAME_RULE.wordStrip,
  latinRankWords: new Set(ORGANISM_NAME_RULE.latinRankWords),
  strainLineWords: new Set(ORGANISM_NAME_RULE.strainLineWords),
  notEpithets: new Set(ORGANISM_NAME_RULE.notEpithets),
  organismNoun: searchPattern(ORGANISM_NAME_RULE.organismNoun),
  statusSuffix: fullPattern(ORGANISM_NAME_RULE.statusSuffix),
  designationPart: searchPattern(ORGANISM_NAME_RULE.designationPart),
  lowercaseWord: fullPattern(ORGANISM_NAME_RULE.lowercaseWord),
  lowercaseStrain: fullPattern(ORGANISM_NAME_RULE.lowercaseStrain),
  strainSeparator: searchPattern(ORGANISM_NAME_RULE.strainSeparator)
});
const BROWSER_EQUAL_TEXT = /^[\t\n\v\f\r\x20-\x7e×]*$/;

/** @param {string} text Python's `" ".join(text.split())`. */
const wordsOf = (text) => text.split(/\s+/).filter(Boolean);
/** @param {string} text */
const lettersOf = (text) => text.toLowerCase().replace(/[^0-9a-z]+/g, '');
/** @param {string} word @param {string} chars Python's `str.strip(chars)`. */
const stripChars = (word, chars) => {
  let start = 0;
  let end = word.length;
  while (start < end && chars.includes(word[start])) start += 1;
  while (end > start && chars.includes(word[end - 1])) end -= 1;
  return word.slice(start, end);
};

/**
 * The index of the first word where the name spells the strain, or null.
 * @param {string[]} tokens
 * @param {string} strain
 * @returns {number | null}
 */
const namesStrain = (tokens, strain) => {
  const target = lettersOf(strain);
  if (!target) return null;
  for (let index = 0; index < tokens.length; index += 1) {
    const parts = tokens[index].split(NAME.designationPart).filter(Boolean).map(lettersOf);
    if (parts.includes(target)) return index;
    let joined = '';
    for (const later of tokens.slice(index)) {
      joined += lettersOf(later);
      if (joined === target) return index;
      if (!target.startsWith(joined)) break;
    }
  }
  return null;
};

/**
 * The words after the taxon, then the strain unless the name holds it (OV-1830).
 * @param {string[]} rest
 * @param {string} strain
 * @param {string[]} nameTokens
 */
const strainLineOf = (rest, strain, nameTokens) => {
  const words = rest.join(' ');
  if (!lettersOf(strain) || namesStrain(nameTokens, strain) !== null) return words;
  const missing = strain.split(NAME.strainSeparator).filter(Boolean).filter((part) => namesStrain(nameTokens, part) === null);
  return `${words} ${missing.join('; ')}`.trim();
};

/** @param {string} token */
const isEpithet = (token) => {
  const last = token.slice(token.lastIndexOf('-') + 1);
  return NAME.epithet.test(token) && !NAME.notEpithets.has(last) && !NAME.organismNoun.test(last);
};

/** @param {string[]} tokens @param {number} start */
const parentheticalEnd = (tokens, start) => {
  if (start >= tokens.length || !tokens[start].startsWith('(')) return start;
  let depth = 0;
  for (let end = start; end < tokens.length; end += 1) {
    depth += tokens[end].split('(').length - tokens[end].split(')').length;
    if (depth <= 0) return end + 1;
  }
  return start;
};

/** @param {string[]} words @returns {string | null} */
const nameSuffix = (words) => {
  const text = words.join(' ');
  if (NAME.statusSuffix.test(text)) return text;
  const inner = text.startsWith('(') && text.endsWith(')') ? wordsOf(text.slice(1, -1)) : [];
  if (inner.length >= 2 && NAME.genus.test(inner[0])) {
    if (isEpithet(inner[1])) return `(<i>${inner[0]} ${inner[1]}</i>${inner.slice(2).map((word) => ` ${word}`).join('')})`;
    if (NAME.unnamedHostWords.has(inner[1])) return `(<i>${inner[0]}</i> ${inner.slice(1).join(' ')})`;
  }
  return null;
};

/**
 * The nomenclature code the record's lineage names, or the code of every ending.
 * @param {readonly string[]} lineage
 * @returns {NomenclatureCode}
 */
const nomenclatureCode = (lineage) => {
  for (const word of lineage) {
    const code = NAME.codeLineages.get(word);
    if (code !== undefined) return code;
  }
  return NAME.anyCode;
};

/**
 * The taxon line's parts and the number of words they take, or null to keep the name whole.
 * @param {string[]} tokens
 * @param {number} strainAt
 * @param {NomenclatureCode} code
 * @returns {[string[], number] | null}
 */
const taxonWords = (tokens, strainAt, code) => {
  const bracketed = tokens[0].match(NAME.bracketedGenus);
  const genus = bracketed ? bracketed[1] : tokens[0];
  const hyphen = code === NAME.hyphenGenusCode ? genus.match(NAME.hyphenGenus) : null;
  const hyphenGenus = hyphen !== null
    && !NAME.notEpithets.has(hyphen[1].toLowerCase()) && !NAME.notEpithets.has(hyphen[2]);
  if (!(bracketed || NAME.genus.test(genus) || hyphenGenus) || NAME.aboveGenus[code].test(genus)) return null;
  const parts = [bracketed ? `[<i>${genus}</i>]` : `<i>${genus}</i>`];
  if (tokens.length === 1) return [parts, 1];
  if (tokens[1] === NAME.unnamedSpecies) {
    const end = parentheticalEnd(tokens, 2);
    const homonym = end > 2 && tokens[2] === NAME.homonymStart;
    return [[...parts, NAME.unnamedSpecies, ...(homonym ? tokens.slice(2, end) : [])], homonym ? end : 2];
  }
  if (strainAt <= 1 || !isEpithet(tokens[1])) return null;
  parts.push(`<i>${tokens[1]}</i>`);
  let index = 2;
  while (index < strainAt && NAME.latinRankWords.has(tokens[index])) {
    const rank = tokens.slice(index, index + 2).join(' ') === NAME.formaSpecialis ? NAME.formaSpecialis : tokens[index];
    const epithetAt = index + wordsOf(rank).length;
    if (epithetAt >= strainAt || !isEpithet(tokens[epithetAt])) return null;
    parts.push(`${rank} <i>${tokens[epithetAt]}</i>`);
    index = epithetAt + 1;
  }
  if (
    index === 2
    && index < strainAt
    && isEpithet(tokens[index])
    && (index + 1 === tokens.length || index + 1 === strainAt || !NAME.lowercaseWord.test(tokens[index + 1]))
  ) {
    parts.push(`<i>${tokens[index]}</i>`);
    index += 1;
  }
  for (;;) {
    const end = parentheticalEnd(tokens, index);
    const suffix = end > index ? nameSuffix(tokens.slice(index, end)) : null;
    if (!suffix) break;
    parts.push(suffix);
    index = end;
  }
  const rest = tokens.slice(index);
  if (rest.length > 0 && index < strainAt && /^[a-z]/.test(rest[0]) && !NAME.strainLineWords.has(rest[0])) return null;
  if (rest.some((word) => NAME.organismNoun.test(stripChars(word.toLowerCase(), NAME.wordStrip).split('-').pop() || ''))) {
    return null;
  }
  return [parts, index];
};

/**
 * A hybrid name or formula as text with `<i>`, or null when a part is no taxon
 * (_hybrid_line): a sign before a capital starts a parent, a sign before an
 * epithet stays in the nothotaxon, and every sign stays as written and upright.
 * @param {string[]} tokens
 * @param {NomenclatureCode} code
 * @returns {string | null}
 */
const hybridLine = (tokens, code) => {
  /** @type {Array<Array<[string, string]>>} each parent: [sign before the word, word] */
  const parents = [];
  let sign = '';
  for (const token of tokens) {
    if (NAME.hybridSigns.has(token)) {
      if (sign) return null;
      sign = `${token} `;
      continue;
    }
    let word = token;
    if (token.startsWith(NAME.joinedHybridSign) && token.length > 1) {
      if (sign) return null;
      sign = NAME.joinedHybridSign;
      word = token.slice(NAME.joinedHybridSign.length);
    }
    if (sign && NAME.parentStart.test(word)) parents.push([]);
    else if (sign && !(parents.length > 0 && isEpithet(word))) return null;
    else if (parents.length === 0) parents.push([]);
    parents[parents.length - 1].push([sign, word]);
    sign = '';
  }
  if (sign || parents.length === 0) return null;
  /** @type {string[]} */
  const words = [];
  for (const parent of parents) {
    const plain = parent.map(([, word]) => word);
    const reading = taxonWords(plain, plain.length, code);
    if (!reading) return null;
    const [parts, used] = reading;
    const marked = parts.join(' ').split(' ');
    if (marked.length !== used || parent.slice(used).some(([before]) => before)) return null;
    const texts = [...marked, ...plain.slice(used)];
    parent.forEach(([before], index) => words.push(before + texts[index]));
  }
  return words.join(' ').replaceAll('</i> <i>', ' ');
};

/**
 * A name the rule keeps whole, as text with `<i>` (_whole_name_line): a hybrid
 * read part by part, or a placeholder whose higher-taxon word is italic when
 * the code sets it so and the lineage holds the word as written.
 * @param {string} name
 * @param {string[]} tokens
 * @param {readonly string[]} lineage
 * @returns {string}
 */
const wholeNameLine = (name, tokens, lineage) => {
  const code = nomenclatureCode(lineage);
  if (NAME.hybrid.test(name)) return hybridLine(tokens, code) || name;
  const higher = NAME.italicAboveGenus.get(code);
  const at = tokens.length > 1 && tokens[0] === NAME.placeholderPrefix ? 1 : 0;
  if (higher === undefined || !higher.test(tokens[at]) || !lineage.includes(tokens[at])) return name;
  return [...tokens.slice(0, at), `<i>${tokens[at]}</i>`, ...tokens.slice(at + 1)].join(' ');
};

/**
 * A record's Auto name as a taxon line and a strain line (text with `<i>`),
 * as split_organism_lines writes them.
 * @param {string} rawOrganism
 * @param {string} rawStrain
 * @param {readonly string[]} lineage The record's lineage, highest taxon first.
 * @returns {{ taxon: string, strain: string }}
 */
const organismNameLines = (rawOrganism, rawStrain, lineage) => {
  const organism = wordsOf(rawOrganism).join(' ');
  const strain = wordsOf(rawStrain).join(' ');
  const prefix = organism.match(NAME.candidatusPrefix);
  const name = prefix ? organism.slice(prefix[0].length) : organism;
  const tokens = wordsOf(name);
  const whole = wordsOf(organism);
  if (!NAME.hasLetter.test(name) || NAME.nonOrganismNames.has(name.toLowerCase())) return { taxon: '', strain };
  const strainLine = strainLineOf([], strain, whole);
  // A Candidatus name kept whole: an italic "Ca.", then the upright name.
  const kept = { taxon: prefix ? `${NAME.candidatusMark} ${name}` : organism, strain: strainLine };
  const top = lineage.length > 0 ? lineage[0] : null;
  if (top === NAME.virusLineage || (
    !NAME.cellularLineages.has(top || '')
    && tokens.some((token) => NAME.virusWord.test(token) || NAME.virusAcronym.test(token))
  )) {
    if (!prefix && tokens.length === 2 && NAME.ictvGenus.test(tokens[0]) && NAME.epithet.test(tokens[1])) {
      return { taxon: `<i>${organism}</i>`, strain: strainLine };
    }
    return kept;
  }
  // A name read as no taxon stays whole (wholeNameLine), a Candidatus name after its "Ca.".
  const keptWhole = () => (prefix ? kept : { taxon: wholeNameLine(name, tokens, lineage), strain: strainLine });
  if (
    NAME.nonOrganismStart.test(name)
    || NAME.hybrid.test(name)
    || tokens.some((token) => NAME.sequenceWords.has(stripChars(token.toLowerCase(), NAME.wordStrip)))
  ) {
    return keptWhole();
  }
  const strainAt = namesStrain(tokens, strain);
  const noBoundary = strainAt === null || strainAt < 2 || NAME.lowercaseStrain.test(strain);
  const taxon = taxonWords(tokens, noBoundary ? tokens.length : strainAt, nomenclatureCode(lineage));
  if (!taxon) return keptWhole();
  const [parts, used] = taxon;
  let line = parts.join(' ').replaceAll('</i> <i>', ' ');
  if (prefix) line = `${NAME.candidatusMark} ${line.replace(/<\/?i>/g, '')}`;
  return { taxon: line, strain: strainLineOf(tokens.slice(used), strain, whole) };
};

/**
 * The record's Auto name on one line, as format_inferred_definition writes it;
 * text the browser cannot read as Python does, and text with markup
 * characters (Python keeps it as written), declines to the Worker.
 * @param {{ organism: unknown, strain: unknown, lineage: readonly string[] }} fields
 *   `lineage` is the record's lineage (`GenBankHeader.lineage`), highest taxon first.
 */
export const formatInferredOrganismStrain = ({ organism, strain, lineage }) => {
  const rawOrganism = String(organism || '');
  const rawStrain = String(strain || '');
  if (![rawOrganism, rawStrain, ...lineage].every((text) => BROWSER_EQUAL_TEXT.test(text))) {
    declineToPythonReader('This organism name');
  }
  if (/[&<>]/.test(rawOrganism + rawStrain)) declineToPythonReader('An organism name with markup characters');
  const lines = organismNameLines(rawOrganism, rawStrain, lineage);
  return [lines.taxon, lines.strain].filter(Boolean).join(' ');
};

/**
 * @param {unknown} chunk
 * @param {GenBankHeader | null} [header]
 */
export const extractGenBankMetadata = (chunk, header = undefined) => {
  const text = String(chunk || '');
  const sourceMatch = text.match(/^ {5}source\s+[\s\S]*?(?=^ {5}[a-z]|\/\/)/mi);
  const sourceBlock = sourceMatch ? sourceMatch[0] : text;

  /** @param {string} key @param {string} block */
  const extractQualifier = (key, block) => {
    const regex = new RegExp(`/${key}="([^"]*(?:\\r?\\n {21}[^"]*)*)"`, 'i');
    const match = block.match(regex);
    if (!match) return '';
    // trim() and \s remove U+FEFF, which Python's str.strip keeps (OV-1833).
    if (match[1].includes('\uFEFF')) declineToPythonReader('A source qualifier with U+FEFF');
    return match[1].replace(/\r?\n\s+/g, ' ').trim();
  };

  const scanned = header === undefined ? scanGenBankHeader(text) : header;
  // infer_record_source_metadata prefers the source /organism to ORGANISM.
  const organism = extractQualifier('organism', sourceBlock) || scanned?.organism || '';
  const strain = extractQualifier('strain', sourceBlock);
  const isolate = extractQualifier('isolate', sourceBlock);

  // infer_record_source_metadata reads /isolate before /strain.
  const effectiveStrain = isolate || strain || '';
  const inferredDefinition = formatInferredOrganismStrain({
    organism,
    strain: effectiveStrain,
    lineage: scanned ? scanned.lineage : []
  });
  return { organism, strain: effectiveStrain, inferredDefinition };
};

/**
 * @param {SequenceRecordsPayload | null | undefined} payload
 * @returns {SequenceRecord[]}
 */
export const normalizeSequenceRecords = (payload) => {
  if (payload?.error) throw payload.error;
  if (!Array.isArray(payload?.records)) throw new Error('Record list response is invalid.');

  /** @type {SequenceRecord[]} */
  const records = [];
  const seenSelectors = new Set();
  payload.records.forEach((entry, index) => {
    const selector = String(entry?.selector ?? `#${index + 1}`).trim();
    if (!selector || seenSelectors.has(selector)) return;
    seenSelectors.add(selector);
    const topology = entry?.topology ?? entry?.detectedTopology;
    /** @type {SequenceRecord} */
    const record = {
      selector,
      recordId: String(entry?.record_id ?? entry?.recordId ?? '').trim() || `Record_${index + 1}`,
      recordLength: normalizeRecordLength(entry?.record_length ?? entry?.recordLength),
      detectedTopology: topology === 'circular' || topology === 'linear' ? topology : 'unknown'
    };
    // The loader's names as Python strips them (a U+FEFF stays; OV-1833).
    const organism = pythonStrip(String(entry?.organism ?? ''));
    const strain = pythonStrip(String(entry?.strain ?? ''));
    const inferredDefinition = pythonStrip(String(entry?.inferredDefinition ?? entry?.inferred_definition ?? ''));
    if (organism) record.organism = organism;
    if (strain) record.strain = strain;
    if (inferredDefinition) record.inferredDefinition = inferredDefinition;
    records.push(record);
  });

  if (records.length === 0) throw new Error('No records found.');
  return records;
};

/** @param {unknown} text */
const parseGenBankRecordText = (text) => {
  const records = String(text || '')
    .split(/^\/\/\s*$/m)
    .map((chunk) => {
      const header = scanGenBankHeader(chunk);
      if (!header) return null;
      const metadata = extractGenBankMetadata(chunk, header);
      return {
        record_id: header.recordId,
        record_length: header.recordLength,
        topology: header.topology,
        organism: metadata.organism,
        strain: metadata.strain,
        inferredDefinition: metadata.inferredDefinition
      };
    })
    .filter(Boolean)
    .map((record, index) => ({ ...record, selector: `#${index + 1}` }));
  return normalizeSequenceRecords({ records });
};

// Sequence entries with Biopython's FASTA rules; text before the first record
// or an entry without an ID is left to the Python reader.
/** @param {string[]} lines */
const fastaEntries = (lines) => {
  /** @type {{ id: string, length: number }[]} */
  const entries = [];
  /** @type {{ id: string, length: number } | null} */
  let current = null;
  lines.forEach((line) => {
    if (line.startsWith('>')) {
      const id = line.slice(1).trim().split(/\s+/)[0];
      if (!id) declineToPythonReader('A FASTA entry without an ID');
      current = { id, length: 0 };
      entries.push(current);
    } else if (current) {
      current.length += line.replace(/\s+/g, '').length;
    } else if (line.trim()) {
      declineToPythonReader('Text before the first FASTA entry');
    }
  });
  return entries;
};

/** @param {unknown} text */
const parseFastaRecordText = (text) => normalizeSequenceRecords({
  records: fastaEntries(String(text || '').split(/\r?\n/)).map((entry, index) => ({
    selector: `#${index + 1}`,
    record_id: entry.id,
    record_length: entry.length
  }))
});

// The record IDs gbdraw's GFF3 reader (gbdraw/io/gff3_records.py) builds from a
// GFF3 file: the seqid of every feature line before ##FASTA and every embedded
// FASTA entry. Lines that reader would reject or match by NCBI-style IDs are
// left to the Python reader.
/** @param {unknown} text */
const gffRecordIds = (text) => {
  const lines = String(text || '').split(/\r?\n/);
  /** @type {Set<string>} */
  const ids = new Set();
  let index = 0;
  for (; index < lines.length; index += 1) {
    const line = lines[index].trim();
    if (line.startsWith('##')) {
      if (line.slice(2) === 'FASTA') {
        index += 1;
        break;
      }
      continue;
    }
    if (!line || line.startsWith('#')) continue;
    const columns = line.split('\t');
    const [seqid, , , start, end] = columns;
    if (columns.length < 8 || seqid === '.' || seqid.includes('|')
      || !/^\d+$/.test(start) || !/^\d+$/.test(end)) {
      declineToPythonReader('This GFF3 line');
    }
    ids.add(seqid);
  }
  fastaEntries(lines.slice(index)).forEach(({ id }) => {
    if (id.includes('|')) declineToPythonReader('An NCBI-style embedded FASTA ID');
    ids.add(id);
  });
  return ids;
};

// load_gff_fasta keeps the GFF3 records the FASTA file names, in FASTA order.
// A GFF3 record missing from the FASTA file is the loader's error to report.
/** @param {unknown} gffText @param {unknown} fastaText */
const parseGffFastaRecordText = (gffText, fastaText) => {
  const fasta = fastaEntries(String(fastaText || '').split(/\r?\n/));
  const fastaIds = new Set(fasta.map(({ id }) => id));
  if (fastaIds.size !== fasta.length) declineToPythonReader('A FASTA file with repeated IDs');
  const gffIds = gffRecordIds(gffText);
  gffIds.forEach((id) => {
    if (!fastaIds.has(id)) declineToPythonReader('A GFF3 record without a FASTA entry');
  });
  return normalizeSequenceRecords({
    records: fasta.filter(({ id }) => gffIds.has(id)).map((entry, index) => ({
      selector: `#${index + 1}`,
      record_id: entry.id,
      record_length: entry.length
    }))
  });
};

/** @param {unknown} text @param {unknown} format */
export const parseSequenceRecordText = (text, format) => {
  if (format === 'genbank') return parseGenBankRecordText(text);
  if (format === 'fasta') return parseFastaRecordText(text);
  throw new Error(`Unsupported format: ${String(format)}.`);
};

/** @param {Uint8Array} bytes */
const startsWithUtf8ByteOrderMark = (bytes) => (
  bytes[0] === 0xef && bytes[1] === 0xbb && bytes[2] === 0xbf
);

// The text the browser readers (the record lists here, the LOSAT FASTA in
// run-analysis.js) read from a file's bytes, or null to decline to the Python
// reader. Bytes that start with a UTF-8 byte order mark decline. The Python
// readers now drop the mark as the browser's text decoder does (OV-2354), so
// the decline only costs a Worker read.
/** @param {Uint8Array} bytes @returns {string | null} */
export const browserReaderText = (bytes) => (
  startsWithUtf8ByteOrderMark(bytes) ? null : bytesToText(bytes)
);

// The text the no-Worker fast path reads, or null to decline to the Worker. A
// Session resource view reads its bytes like a File, with the same rule (OV-1599).
/** @param {FileLike | null | undefined} file @returns {Promise<string | null>} */
const readFastPathText = async (file) => {
  if (getSessionResourceSource(file)) return browserReaderText(await readFileBytes(file));
  if (typeof file?.text !== 'function') return null;
  if (typeof file.arrayBuffer !== 'function') return file.text();
  return browserReaderText(await readFileBytes(file));
};

// A browser read that fails declines to the Worker, except the gzip cap refusal, which Python gives too (R4).
/** @param {unknown} error @returns {null} */
const declineUnlessRefused = (error) => {
  if (isInputExpansionRefusal(error)) throw error;
  return null;
};

// The fast path returns exactly the records the loader reads, or declines.
/**
 * @param {FileLike[]} files
 * @param {(...texts: string[]) => SequenceRecord[]} parse
 * @returns {Promise<SequenceRecord[] | null>}
 */
const fastPathRecords = async (files, parse) => {
  try {
    const texts = await Promise.all(files.map(readFastPathText));
    return texts.every((text) => typeof text === 'string') ? parse(...texts) : null;
  } catch (error) {
    return declineUnlessRefused(error);
  }
};

// The one owner of what is read from a source File (OV-1587): the record lists
// of the Linear cards, the Circular refresh, a draft Save and the comparison
// frame, the ring comparison sequence with its digest, and what Generate reads
// for LOSAT (the parsed sequences, the Circular reference FASTA, and the
// Worker's FASTA and protein extractions). Each read is kept once per File
// object (or per ordered list of Files) and key, and once per resource for the
// views of one Session resource (`sessionResourceReadOwner`): an uploaded File
// never changes its bytes, nor does a Session resource once its table is adopted.
// A failed read is not kept; each reader keeps an error it treats as final in
// its own state. A read of several Files (a GFF3 and its FASTA, the files of a
// ring's comparison genome) is kept per ordered list of them.
/**
 * @typedef {{ reads: Map<string, Promise<unknown>>, paired: WeakMap<object, FileReads> }} FileReads
 */
/** @type {WeakMap<object, FileReads>} */
const fileReads = new WeakMap();

/**
 * @param {WeakMap<object, FileReads>} byFile
 * @param {object} file A File, or the resource of a Session resource view (`sessionResourceReadOwner`).
 * @returns {FileReads}
 */
const fileReadsOf = (byFile, file) => {
  let held = byFile.get(file);
  if (!held) byFile.set(file, held = { reads: new Map(), paired: new WeakMap() });
  return held;
};

/**
 * @template T
 * @param {readonly [FileLike, ...FileLike[]]} files The File; a GFF3 File and its FASTA File; or the Files of a ring's
 *   comparison genome, in the listed order.
 * @param {string} key What is read from them: its kind, then `:` and the settings of the reading.
 * @param {() => Promise<T>} read
 * @param {number} [limit] How many reads of this kind the File keeps, the oldest dropped first.
 * @returns {Promise<T>}
 */
export const readOncePerFile = (files, key, read, limit = Infinity) => {
  const [file, ...pairedFiles] = files;
  const { reads } = pairedFiles.reduce(
    (owner, pairedFile) => fileReadsOf(owner.paired, sessionResourceReadOwner(pairedFile)),
    fileReadsOf(fileReads, sessionResourceReadOwner(file))
  );
  const held = /** @type {Promise<T> | undefined} */ (reads.get(key));
  if (held) return held;
  if (Number.isFinite(limit)) {
    const kind = key.slice(0, key.indexOf(':') + 1);
    const sameKind = [...reads.keys()].filter((readKey) => readKey.startsWith(kind));
    if (sameKind.length >= limit) reads.delete(sameKind[0]);
  }
  // The reads of one reading share the files' bytes, which the page drops when it ends (`holdReadBytes`).
  const releaseReads = holdReadBytes();
  const started = (async () => read())().finally(releaseReads);
  reads.set(key, started);
  started.catch(() => { if (reads.get(key) === started) reads.delete(key); });
  return started;
};

/**
 * A record of a sequence file, in file order, as the browser sequence readers (LOSAT, the restored match
 * sequences) parse it. `sequence` is null for a GenBank record without one (a CON record): it keeps its place,
 * so `#N` and the automatic first record name the records Python reads, and only the Python reader reports its
 * sequence. `aliases` are the names a match may give the record: its ID, then the GenBank VERSION, ACCESSION and
 * LOCUS names or the whole FASTA header.
 * @typedef {{ id: string, aliases: readonly string[], sequence: string | null }} ParsedSequenceRecord
 */
/** @param {unknown} text @returns {ParsedSequenceRecord[]} */
const parseFastaRecordsFast = (text) => {
  /** @type {ParsedSequenceRecord[]} */
  const records = [];
  let current = /** @type {{ id: string, header: string, parts: string[] } | null} */ (null);
  /** @param {{ id: string, header: string, parts: string[] }} entry */
  const push = ({ id, header, parts }) => records.push({
    id, aliases: [...new Set([id, header].filter(Boolean))], sequence: parts.join('').toUpperCase()
  });
  String(text || '').split(/\r?\n/).forEach((line) => {
    if (line.startsWith('>')) {
      if (current) push(current);
      const header = line.slice(1).trim();
      current = { id: header.split(/\s+/)[0] || `record_${records.length + 1}`, header, parts: [] };
      return;
    }
    if (current && line.trim()) current.parts.push(line.replace(/\s+/g, ''));
  });
  if (current) push(current);
  return records;
};
/** @param {unknown} text @returns {ParsedSequenceRecord[]} */
const parseGenbankRecordsFast = (text) => {
  /** @type {ParsedSequenceRecord[]} */
  const records = [];
  String(text || '').split(/^\/\/\s*$/m).forEach((chunk) => {
    const header = genbankHeaderIds(chunk);
    if (!header) return;
    const { recordId, version, accession, locus } = header;
    const originMatch = chunk.match(/\nORIGIN\b([\s\S]*)$/i);
    const sequence = originMatch ? originMatch[1].replace(/[^A-Za-z]/g, '').toUpperCase() : '';
    records.push({
      id: recordId,
      aliases: [...new Set([recordId, version, accession, locus].filter(Boolean))],
      sequence: sequence || null
    });
  });
  return records;
};
/**
 * @param {string} text
 * @param {string} fmt `genbank` or `fasta`.
 * @returns {ParsedSequenceRecord[]}
 */
export const parseSequenceRecordsFast = (text, fmt) => (
  fmt === 'genbank' ? parseGenbankRecordsFast(text) : parseFastaRecordsFast(text)
);
/**
 * A file's records, parsed once per File and format, frozen, or null when only the Python reader reads the
 * file (`browserReaderText`); `parsed` says whether this call read the file.
 * @param {FileLike} file
 * @param {string} fmt `genbank` or `fasta`.
 * @returns {Promise<{ records: readonly ParsedSequenceRecord[] | null, parsed: boolean }>}
 */
export const readParsedSequenceRecords = async (file, fmt) => {
  let parsed = false;
  const records = await readOncePerFile([file], `sequence-records:${fmt}`, async () => {
    parsed = true;
    // Decoded from the bytes Generate already read: a Session resource view would keep a text read beside them.
    const text = browserReaderText(await readFileBytes(file));
    return text === null ? null : Object.freeze(parseSequenceRecordsFast(text, fmt).map((record) => Object.freeze({
      ...record, aliases: Object.freeze(record.aliases)
    })));
  });
  return { records, parsed };
};

/**
 * One record of the Worker's `readAllSequenceRecords` reply, as `read_all_sequence_records` writes it: the ID, the
 * names a match may give the record (the ID first), and the sequence (null for a record without one).
 * @typedef {{ id: string, aliases: string[], sequence: string | null }} AllSequenceRecordReply
 */
/**
 * The Worker's `readAllSequenceRecords` reply: every record of the file, or the error the reader raised.
 * @typedef {{ records: AllSequenceRecordReply[] } | { error: unknown }} AllSequenceRecordsPayload
 */
/** @param {unknown} entry @returns {entry is AllSequenceRecordReply} */
const isAllSequenceRecordReply = (entry) => {
  if (typeof entry !== 'object' || entry === null) return false;
  const { id, aliases, sequence } = /** @type {Record<string, unknown>} */ (entry);
  return typeof id === 'string'
    && Array.isArray(aliases) && aliases.every((alias) => typeof alias === 'string')
    && (sequence === null || typeof sequence === 'string');
};
/**
 * The records of a `readAllSequenceRecords` reply, frozen. A reply that is not one fails as a helper protocol error,
 * as an invalid record list does; it is not kept.
 * @param {AllSequenceRecordsPayload | undefined} payload
 * @returns {readonly ParsedSequenceRecord[]}
 */
const allSequenceRecordsFromReply = (payload) => {
  if (payload && 'error' in payload) throw payload.error;
  if (!payload || !Array.isArray(payload.records) || !payload.records.every(isAllSequenceRecordReply)) {
    throw diagnosticError('HELPER_PROTOCOL', {}, {
      stage: 'helper', operation: DIAGRAM_HELPER_OPERATIONS.READ_ALL_SEQUENCE_RECORDS
    });
  }
  return Object.freeze(payload.records.map(({ id, aliases, sequence }) => Object.freeze({
    id, aliases: Object.freeze([...aliases]), sequence
  })));
};
/**
 * Every record of a sequence file, in file order, as the CLI loader reads it. The browser records
 * (`readParsedSequenceRecords`) serve when the browser reader and the record-list rules (`parseSequenceRecordText`)
 * both take the file; otherwise the Worker reads it (OV-1599): a file that starts with a UTF-8 byte order mark,
 * or a FASTA entry without an ID, which Python names '' and the browser record_N.
 * Frozen, read once per File and format. The Circular conservation reference and the restored Linear and reference
 * match sequences read it.
 * @param {FileLike} file
 * @param {string} fmt `genbank` or `fasta`.
 * @param {HelperOperationRunner<AllSequenceRecordsPayload>} [runHelperOperation]
 * @returns {Promise<readonly ParsedSequenceRecord[]>}
 */
export const readAllSequenceRecords = (file, fmt, runHelperOperation = runDiagramHelperOperation) => (
  readOncePerFile([file], `all-sequence-records:${fmt}`, async () => {
    // A browser read that throws (a LOCUS line it cannot read exactly) declines to the Worker too (R4).
    const { records } = await readParsedSequenceRecords(file, fmt).catch((error) => ({ records: declineUnlessRefused(error) }));
    if (records && await fastPathRecords([file], (text) => parseSequenceRecordText(text, fmt))) return records;
    const { result } = await runHelperOperation(DIAGRAM_HELPER_OPERATIONS.READ_ALL_SEQUENCE_RECORDS, {
      format: fmt, files: [await helperInputFile('source', file)]
    });
    return allSequenceRecordsFromReply(result);
  })
);

// Each caller of a record list gets its own copy of the records.
/** @param {Promise<SequenceRecord[]>} read */
const copiedRecords = (read) => read.then((records) => records.map((record) => ({ ...record })));

/**
 * @param {{
 *   file: FileLike | null | undefined, format: string,
 *   runHelperOperation?: HelperOperationRunner<SequenceRecordsPayload>
 * }} options
 */
export const discoverSequenceRecords = async ({
  file,
  format,
  runHelperOperation = runDiagramHelperOperation
}) => {
  if (!file) throw new Error('A sequence file is required.');
  return copiedRecords(readOncePerFile([file], `records:${format}`, async () => {
    const records = await fastPathRecords([file], (text) => parseSequenceRecordText(text, format));
    if (records) return records;
    const response = await runHelperOperation(
      DIAGRAM_HELPER_OPERATIONS.LIST_SEQUENCE_RECORDS,
      {
        format,
        files: [await helperInputFile('source', file)]
      }
    );
    return normalizeSequenceRecords(response.result);
  }));
};

/**
 * A ring's comparison genome as the Python ring reader reads it (D12): the
 * LOSAT query FASTA of every record of its files, in the listed order, the
 * label its first file names itself (GenBank / DDBJ: first record's
 * DEFINITION, then organism) or null (FASTA), and the ID of each record of
 * the FASTA, in its order ('' for a FASTA entry without an ID). `genomeFiles` gives each file's lengths, which the
 * ring planner reads back (`planRingScales`).
 * @typedef {{ fasta: string, recordLabel: string | null, recordIds: readonly string[],
 *   genomeFiles: readonly RingGenomeFileLengths[] }} ComparisonSequence
 */
/**
 * The Worker's `readComparisonSequence` reply, as `read_comparison_sequence_json` writes it, or the error it raised.
 * @typedef {{ fasta: string, recordLabel: string | null, recordIds: string[], genomeFiles: RingGenomeFileLengths[] }
 *   | { error: unknown }} ComparisonSequencePayload
 */
/** @param {unknown} value @returns {value is number} */
const isCount = (value) => Number.isSafeInteger(value) && /** @type {number} */ (value) >= 0;
/**
 * @param {unknown} payload @param {number} fileCount
 * @returns {payload is { fasta: string, recordLabel: string | null, recordIds: string[], genomeFiles: RingGenomeFileLengths[] }}
 */
const isComparisonSequenceReply = (payload, fileCount) => {
  if (typeof payload !== 'object' || payload === null) return false;
  const { fasta, recordLabel, recordIds, genomeFiles } = /** @type {Record<string, unknown>} */ (payload);
  return typeof fasta === 'string' && (recordLabel === null || typeof recordLabel === 'string')
    && Array.isArray(recordIds) && recordIds.every((recordId) => typeof recordId === 'string')
    && Array.isArray(genomeFiles) && genomeFiles.length === fileCount && genomeFiles.every((file) => (
      typeof file === 'object' && file !== null && isCount(file.length)
      && Array.isArray(file.recordLengths) && file.recordLengths.every(isCount)
    ));
};
// Only the Python ring reader reads the files; there is no fast path. Add Seq and
// every Generate share one read per genome (OV-1545), frozen, as every reader gets it.
/**
 * @param {{
 *   files: readonly [FileLike, ...FileLike[]],
 *   runHelperOperation?: HelperOperationRunner<ComparisonSequencePayload>
 * }} options The files of one comparison genome, in the listed order.
 * @returns {Promise<ComparisonSequence>}
 */
export const readComparisonSequence = ({
  files,
  runHelperOperation = runDiagramHelperOperation
}) => readOncePerFile(files, 'comparison-sequence', async () => {
  const { result } = await runHelperOperation(
    DIAGRAM_HELPER_OPERATIONS.READ_COMPARISON_SEQUENCE,
    { files: await Promise.all(files.map((file) => helperInputFile('source', file))) }
  );
  if (result && 'error' in result) throw result.error;
  if (!isComparisonSequenceReply(result, files.length)) {
    throw diagnosticError('HELPER_PROTOCOL', {}, {
      stage: 'helper', operation: DIAGRAM_HELPER_OPERATIONS.READ_COMPARISON_SEQUENCE
    });
  }
  const { fasta, recordLabel, recordIds, genomeFiles } = result;
  return Object.freeze({
    fasta, recordLabel, recordIds: Object.freeze([...recordIds]),
    genomeFiles: Object.freeze(genomeFiles.map(({ length, recordLengths }) => ({ length, recordLengths: [...recordLengths] })))
  });
});

/**
 * A ring comparison genome's records as the ring search read them, for the restored match sequences: the ID is
 * the record's ID, its only alias, and the sequence is upper case. The browser reads a FASTA file the browser
 * reader and the record-list rules take (no byte order mark, the first entry starts with '>', every entry has an
 * ID) and whose every entry has a sequence, as the comparison reader would; the comparison reader
 * (`readComparisonSequence`) reads every other file (a byte order mark, GenBank / DDBJ, an entry without an ID),
 * with the IDs its reply names. Frozen, once per File.
 * @param {FileLike} file
 * @param {HelperOperationRunner<ComparisonSequencePayload>} [runHelperOperation]
 * @returns {Promise<readonly ParsedSequenceRecord[]>}
 */
export const readComparisonSequenceRecords = (file, runHelperOperation = runDiagramHelperOperation) => (
  readOncePerFile([file], 'comparison-records', async () => {
    /** @param {string} id @param {string | null} sequence */
    const record = (id, sequence) => Object.freeze({ id, aliases: Object.freeze([id]), sequence });
    const { records } = await readParsedSequenceRecords(file, 'fasta');
    if (records && records.every(({ sequence }) => sequence)
      && await fastPathRecords([file], (text) => parseSequenceRecordText(text, 'fasta'))) {
      return Object.freeze(records.map(({ id, sequence }) => record(id, sequence)));
    }
    const { fasta, recordIds } = await readComparisonSequence({ files: [file], runHelperOperation });
    const sequences = parseSequenceRecordsFast(fasta, 'fasta');
    if (sequences.length !== recordIds.length) {
      throw diagnosticError('HELPER_PROTOCOL', {}, {
        stage: 'helper', operation: DIAGRAM_HELPER_OPERATIONS.READ_COMPARISON_SEQUENCE
      });
    }
    return Object.freeze(sequences.map(({ sequence }, index) => record(recordIds[index], sequence)));
  })
);

// The SHA-256 of a ring genome's FASTA, the LOSAT cache key Generate builds from
// it (OV-1565): digested once per genome, beside its FASTA. Only Generate asks.
/**
 * @param {Parameters<typeof readComparisonSequence>[0]} options
 * @returns {Promise<string>}
 */
export const readComparisonSequenceDigest = (options) => readOncePerFile(
  options.files, 'comparison-sequence-sha256',
  async () => sha256Hex(textToBytes((await readComparisonSequence(options)).fasta))
);

/**
 * The search space of each ring search, in ring order (`RingGenomeScales`, PD-OI-018 revision 6): Python answers it
 * from the owner the CLI ring search reads (`plan_ring_scales_json` of gbdraw/web_support/comparison_sequences.py), so
 * the page passes the CLI's values and sums no genome. The reference's record sources are staged under the ids the
 * next Generate's request names them by (`requestRecordSources`), so that Generate's render reads this plan's parse
 * (a GFF3 reference's FASTA is read once more for its length, as on the command line); each ring sends the file lengths the ring reader answered (`readComparisonSequence`),
 * so no ring file is read again. Kept per set of Files, whose bytes never change.
 * @param {{ sources: readonly CanonicalRecord['source'][], resources: Readonly<Record<string, RawSessionResourceDescriptor>>,
 *   files: readonly FileLike[] }} reference The reference's record sources (`requestRecordSources`).
 * @param {readonly { files: readonly [FileLike, ...FileLike[]] }[]} rings The bound rings, in ring order.
 * @param {'losatn' | 'tlosatx'} program
 * @returns {Promise<RingGenomeScales>}
 */
export const planRingScales = (reference, rings, program) => {
  const files = [...reference.files, ...rings.flatMap(({ files: ringFiles }) => ringFiles)];
  const shape = rings.map(({ files: ringFiles }) => ringFiles.length).join(',');
  return readOncePerFile(/** @type {[FileLike, ...FileLike[]]} */ (files), `ring-scales:${program}:${reference.files.length}:${shape}`, async () => {
    /** @type {RingGenomeInput[]} */
    const ringInputs = await Promise.all(rings.map(async ({ files: ringFiles }) => ({
      // A File without a name is named as Generate's descriptor names it (`serializeFile`).
      names: ringFiles.map((file) => String(file.name || STORED_FILE_DEFAULT_NAME)),
      files: (await readComparisonSequence({ files: ringFiles })).genomeFiles.map(({ length, recordLengths }) => ({
        length, recordLengths: [...recordLengths]
      }))
    })));
    const { result } = await runDiagramHelperOperation(DIAGRAM_HELPER_OPERATIONS.PLAN_RING_SCALES, {
      program,
      referenceSources: reference.sources,
      // The transport validates each descriptor when it stages it.
      resources: /** @type {NonNullable<GenerationPayload['resources']>} */ (reference.resources),
      // A draft built from Files has no Web file bindings: a resource is read by its File's name, else its descriptor's.
      resourceNames: committedResourceReadNameMap({ resources: reference.resources }),
      rings: ringInputs
    });
    return readRingScales(result, rings.length);
  });
};

/**
 * @param {{
 *   gffFile: FileLike | null | undefined, fastaFile: FileLike | null | undefined,
 *   runHelperOperation?: HelperOperationRunner<SequenceRecordsPayload>
 * }} options
 */
export const discoverGffFastaRecords = async ({
  gffFile,
  fastaFile,
  runHelperOperation = runDiagramHelperOperation
}) => {
  if (!gffFile || !fastaFile) throw new Error('GFF3 and FASTA files are required.');
  return copiedRecords(readOncePerFile([gffFile, fastaFile], 'records:gff-fasta', async () => {
    const records = await fastPathRecords([gffFile, fastaFile], parseGffFastaRecordText);
    if (records) return records;
    const response = await runHelperOperation(
      DIAGRAM_HELPER_OPERATIONS.LIST_GFF_FASTA_RECORDS,
      {
        files: [
          await helperInputFile('gff', gffFile),
          await helperInputFile('fasta', fastaFile)
        ]
      }
    );
    return normalizeSequenceRecords(response.result);
  }));
};

/**
 * The records of a FASTA given without GFF3, as Generate draws them. Only the
 * Python loader (`load_fasta`) decides that a record is nucleotide, so the browser
 * has no fast path here and every read goes to the Worker helper (R4).
 * @param {{ file: FileLike | null | undefined, runHelperOperation?: HelperOperationRunner<SequenceRecordsPayload> }} options
 */
export const discoverFastaInputRecords = async ({ file, runHelperOperation = runDiagramHelperOperation }) => {
  if (!file) throw new Error('A FASTA file is required.');
  return copiedRecords(readOncePerFile([file], 'records:fasta-input', async () => {
    const response = await runHelperOperation(DIAGRAM_HELPER_OPERATIONS.LIST_SEQUENCE_RECORDS, {
      format: 'fasta', files: [await helperInputFile('source', file)]
    });
    return normalizeSequenceRecords(response.result);
  }));
};

/**
 * Per record source kind: the reader of an input's records and the helper
 * operation a failure of it names.
 * @type {Readonly<Record<InputTypeSpec['sourceKind'], {
 *   operation: string,
 *   read: (primary: FileLike | null | undefined, paired: FileLike | null | undefined) => Promise<SequenceRecord[]>
 * }>>}
 */
const INPUT_RECORD_READERS = Object.freeze({
  genbank: { operation: 'listSequenceRecords', read: (file) => discoverSequenceRecords({ file, format: 'genbank' }) },
  gffFasta: { operation: 'listGffFastaRecords', read: (gffFile, fastaFile) => discoverGffFastaRecords({ gffFile, fastaFile }) },
  fasta: { operation: 'listSequenceRecords', read: (file) => discoverFastaInputRecords({ file }) }
});

/**
 * The records of one input (a Linear card, or the Circular slots) by its input type.
 * @param {Readonly<InputTypeSpec>} spec
 * @param {FileLike | null | undefined} primaryFile
 * @param {FileLike | null | undefined} pairedFile
 */
export const discoverInputRecords = (spec, primaryFile, pairedFile) => (
  INPUT_RECORD_READERS[spec.sourceKind].read(primaryFile, pairedFile)
);

/**
 * The place (`#k`, its file's record list as Python reads it) of each stored record whose selector is a record ID
 * that a record text reads as a `#N`, by `storedRecordIdKey`: Load gives a Linear card, the Circular Record select
 * and a Circular record range that place, so they draw the record of that ID, as Python does (OV-3311). `unresolved`
 * lists each such record whose file cannot be listed or holds no single record with the ID; it keeps its text.
 * Only such a record's files are read, so a Session without one reads none.
 * @param {readonly { at: string, renderRequest: unknown }[]} requests Each stored request, by where the file holds
 *   its set (`storedResultSets`).
 * @param {(resourceId: string) => FileLike} fileOf A view of the stored resource on the table Load adopted: a card's
 *   later read of the file is this read (`readOncePerFile`).
 * @returns {Promise<{ places: Map<string, string>, unresolved: { path: string, recordId: string }[] }>}
 */
export const readStoredRecordIdPlaces = async (requests, fileOf) => {
  /** @type {Map<string, string>} */
  const places = new Map();
  /** @type {{ path: string, recordId: string }[]} */
  const unresolved = [];
  const read = new Set();
  for (const { at, renderRequest } of requests) {
    const records = typeof renderRequest === 'object' && renderRequest !== null
      ? /** @type {{ readonly records?: unknown }} */ (renderRequest).records : null;
    if (!Array.isArray(records)) continue;
    for (const [index, record] of /** @type {(UnreadStoredRecord | null)[]} */ (records).entries()) {
      const named = storedRecordIdOf(record);
      if (!named || recordSelectorNumber(named.recordId) === null) continue;
      const { recordId, resourceIds, key } = named;
      const spec = inputTypeSpec(inputTypeOfSourceKind(record?.source?.kind));
      if (read.has(key)) continue;
      read.add(key);
      const [primaryFile, pairedFile] = resourceIds;
      const listed = await Promise.resolve()
        .then(() => discoverInputRecords(spec, fileOf(primaryFile), pairedFile === undefined ? null : fileOf(pairedFile)))
        .catch(() => []);
      const matches = listed.filter((entry) => entry.recordId === recordId);
      if (matches.length === 1) places.set(key, matches[0].selector);
      else unresolved.push({ path: `${at}renderRequest.records[${index}].selector.value`, recordId });
    }
  }
  return { places, unresolved };
};

/**
 * The record ID of each stored Linear or Circular request record that names no record of its file (a file of one
 * record, as the CLI writes it), by `storedOneRecordIdKey`, when a Record Order token of its request names a record by
 * an ID no record's selector names: the renderer finds that record by the ID of its record (`record_order_selector`),
 * so Load reads it, the reader refuses a token list the renderer refuses (`refusedRecordPlacement`, OV-3313 review 2),
 * and the projection gives the token's row to that record's card (`recordOrderPlaces`, OV-3473). Only such a request's
 * files are read, and none whose key `known` holds; a file that cannot be listed, or holds other than one record,
 * gives null, so a second read of the same Session reads it no more.
 * @param {readonly { at: string, renderRequest: unknown }[]} requests Each stored request (`storedResultSets`).
 * @param {(resourceId: string) => FileLike} fileOf As for `readStoredRecordIdPlaces`.
 * @param {ReadonlyMap<string, unknown>} [known] Readings Load holds already.
 * @returns {Promise<Map<string, string | null>>}
 */
export const readStoredTokenRecordIds = async (requests, fileOf, known = new Map()) => {
  /** @type {Map<string, string | null>} */
  const recordIds = new Map();
  for (const { renderRequest } of requests) {
    const request = /** @type {{ mode?: unknown, schema?: unknown, records?: unknown, layout?: { multiRecordPositions?: unknown } | null } | null} */ (
      typeof renderRequest === 'object' ? renderRequest : null);
    const tokens = request?.layout?.multiRecordPositions;
    // Linear schemas 2 to 5 turn their tokens into card rows (`olderLinearCardRows` in session-request.js).
    const read = request?.mode === 'circular' || (request?.mode === 'linear' && Number(request.schema) >= 6);
    if (!read || !Array.isArray(tokens) || !Array.isArray(request.records)) continue;
    const records = /** @type {(UnreadStoredRecord | null)[]} */ (request.records);
    const named = new Set(records.map((record) => storedRecordIdOf(record)?.recordId));
    const byId = tokens.map(recordOrderSelector).some((selector) => selector && !selector.startsWith('#') && !named.has(selector));
    if (!byId) continue;
    for (const record of records) {
      const key = storedOneRecordIdKey(record);
      if (key === null || recordIds.has(key) || known.has(key)) continue;
      const [primaryFile, pairedFile] = storedRecordSourceResourceIds(record?.source);
      const listed = await Promise.resolve()
        .then(() => discoverInputRecords(inputTypeSpec(inputTypeOfSourceKind(record?.source?.kind)), fileOf(primaryFile),
          pairedFile === undefined ? null : fileOf(pairedFile)))
        .catch(() => []);
      recordIds.set(key, listed.length === 1 && typeof listed[0].recordId === 'string' ? listed[0].recordId : null);
    }
  }
  return recordIds;
};

/**
 * The Session resource table of each committed request's resources, adopted once, with the record lists read from it
 * by the resources they name (`committedRecordIdentitySources`): a committed Session's resources never change, so each
 * file is listed once per committed Session, however many Generates and card edits read it.
 * @type {WeakMap<object, { table: SessionResourceTable, lists: Map<string, Promise<RecordSourceEntry[]>> }>}
 */
const committedRecordLists = new WeakMap();

/** @param {Readonly<Record<string, unknown>>} resources a committed request's */
const committedReadsOf = (resources) => {
  const held = committedRecordLists.get(resources)
    ?? { table: adoptCurrentSessionResources(/** @type {Record<string, unknown>} */ (resources)), lists: new Map() };
  committedRecordLists.set(resources, held);
  return held;
};

/**
 * The record lists a committed request's records were drawn from (`committedRecordIdentitySources`), with the cards
 * whose request file could not be read (`unread`), which keep their list now.
 * @typedef {RecordIdentitySources & { unread: ReadonlySet<string> }} CommittedRecordSources
 */

/**
 * The records of the file a committed request names by `ids`, listed once per committed Session
 * (`committedRecordLists`); a failed read is not kept, so a later reading tries again.
 * @param {ReturnType<typeof committedReadsOf>} held @param {readonly string[]} ids @param {unknown} kind
 * @returns {Promise<RecordSourceEntry[]>}
 */
const listCommittedRecords = ({ table, lists }, ids, kind) => {
  const key = JSON.stringify([kind, ...ids]);
  const listed = lists.get(key);
  if (listed) return listed;
  const started = (async () => {
    const [primaryFile, pairedFile] = ids.map((id) => createSessionResourceFileView(table, id));
    return buildDisambiguatedRecordEntries(await discoverInputRecords(inputTypeSpec(inputTypeOfSourceKind(kind)), primaryFile, pairedFile ?? null));
  })();
  lists.set(key, started);
  started.catch(() => { if (lists.get(key) === started) lists.delete(key); });
  return started;
};

/**
 * The files a drawing's card holds now, in the order its input type reads them (a missing one null or undefined).
 * @param {Pick<Parameters<typeof committedRecordIdentitySources>[0], 'cards' | 'inputType' | 'inputFiles'>} drawing
 * @param {string} uid
 */
const cardFilesNow = ({ cards, inputType, inputFiles }, uid) => {
  const card = cards.find((entry) => String(entry.uid) === uid);
  const { primaryFile, pairedFile } = inputSourceFiles(inputType, card ?? {});
  return [primaryFile, pairedFile].map((ref) => inputFiles.fileOf(ref));
};

/**
 * The record lists the records of a committed request were drawn from, for its identities when none are kept with it
 * (a Session Load; `drawnRecordIdentities`): each card a record of the request names lists the records of the file the
 * request names for it. That is the card's list now (`sources`) while the card holds that file, else the records of the
 * request's own file, read from the Session resource the request names (`listCommittedRecords`). So a Replace made
 * before a Save and Load moves the feature edits and the Depth rows of each record from the records that request drew
 * (`recordKeyMoves`, `circularDepthRowsAfterRead`, D-05), as a Replace in one sitting does. A card whose request file
 * cannot be read keeps its list now and is named in `unread`, and the read failure is reported
 * (`committedRecordReadFailureCount`): the Generate moves none of its records' feature edits, and its Depth rows cannot
 * be placed (`committedCardRecords`), so both stay where they are.
 * @param {{ records: readonly (IdentityRequestRecord & { source?: Readonly<Record<string, unknown>> | null })[],
 *   resources: Readonly<Record<string, unknown>>, sources: RecordIdentitySources,
 *   cards: readonly (Readonly<Partial<Record<import('./input-types.js').InputSlot, InputFileRef | null>>> & { uid: unknown })[],
 *   inputType: unknown, inputFiles: Pick<import('./history-files.js').InputFileStore, 'fileOf'> }} committed
 *   `records` and `resources`: the committed request's; `cards`: the drawing's cards now (its Circular source cards
 *   or Linear cards), whose files `inputType` reads.
 * @returns {Promise<CommittedRecordSources>}
 */
export const committedRecordIdentitySources = async ({ records, resources, sources, cards: drawingCards, inputType, inputFiles }) => {
  const filesOf = (/** @type {string} */ uid) => cardFilesNow({ cards: drawingCards, inputType, inputFiles }, uid);
  const cards = new Map(sources.cards);
  const read = new Set();
  /** @type {Set<string>} */
  const unread = new Set();
  for (const record of records) {
    const uid = requestRecordCard(String(record.recordKey), sources.cards);
    if (uid === undefined || read.has(uid)) continue;
    read.add(uid);
    const ids = storedRecordSourceResourceIds(record.source);
    const held = filesOf(uid);
    if (ids.length === 0) continue;
    const reads = committedReadsOf(resources);
    if (ids.every((id, index) => sessionResourceSource(held[index]) !== null
      && matchesSessionResourceDescriptor(held[index], adoptedSessionResourceDescriptor(reads.table, id)))) continue;
    let listed;
    try {
      listed = await listCommittedRecords(reads, ids, record.source?.kind);
    } catch (error) {
      // The request's file cannot be read: the card keeps its list now, for the feature edits and the Depth rows.
      recordStructuralMetric('committedRecordReadFailureCount', 1, { card: uid, error: String(error) });
      unread.add(uid);
      continue;
    }
    cards.set(uid, listed);
  }
  return { ...sources, cards, unread };
};

/**
 * The identities of a committed request's records, with the cards whose request file could not be read.
 * @typedef {{ identities: readonly import('./record-draw-selection.js').DrawnRecordIdentity[],
 *   unread: ReadonlySet<string> }} CommittedIdentities
 */

/**
 * The identities of the records a committed request drew (OV-1949, OV-3846): those its Generate kept with it
 * (`kept`), else (a Session Load) read from the files it was drawn from (`committedRecordIdentitySources`). None for a
 * request of no records (or of the other mode: its caller passes none).
 * @param {Parameters<typeof committedRecordIdentitySources>[0]
 *   & { kept: readonly import('./record-draw-selection.js').DrawnRecordIdentity[] | undefined }} committed
 * @returns {Promise<CommittedIdentities>}
 */
export const committedRequestIdentities = async ({ kept, ...committed }) => {
  if (committed.records.length === 0) return { identities: [], unread: new Set() };
  if (kept) return { identities: kept, unread: new Set() };
  const sources = await committedRecordIdentitySources(committed);
  return { identities: drawnRecordIdentities(committed.records, sources), unread: sources.unread };
};

/**
 * The Worker's `continuedFeatureIds` request: the files of a card's record source then (`previous`, the committed
 * request's) and now (`next`), each in the order its kind reads them, and the records that continue one another by
 * their places (`pairs`, [then, now]).
 * @typedef {{ previousKind: string, nextKind: string, pairs: [number, number][], files: WorkerInputFile[] }}
 *   ContinuedFeatureIdsPayload
 */
/**
 * Its reply, as `continued_feature_ids_json` writes it (gbdraw/web_support/continued_features.py): for each pair, the
 * new ID of each feature ID of the record then that continues.
 * @typedef {{ maps: Record<string, string>[] }} ContinuedFeatureIdsReply
 */
/** @param {unknown} reply @param {number} count @returns {reply is ContinuedFeatureIdsReply} */
const isContinuedFeatureIdsReply = (reply, count) => {
  const maps = typeof reply === 'object' && reply !== null ? /** @type {{ maps?: unknown }} */ (reply).maps : null;
  return Array.isArray(maps) && maps.length === count && maps.every((map) => typeof map === 'object' && map !== null
    && Object.values(map).every((id) => typeof id === 'string'));
};

/**
 * The feature IDs a Generate moves feature edits between (OV-4034, PD-OI-2189): for each record that continues a
 * committed record as a new version of its accession (`continuedRecordPairs`), by the record key its rows move to, each
 * feature ID of the committed record with the ID of the same feature in the new record. Python reads the file the
 * committed request drew (its Session resource, `committedReadsOf`) and the card's file now with the render's loader,
 * and names a feature only when its type and location name one feature in each record (`continued_feature_ids`); the
 * edits of any other feature are pruned at the Generate, as before. A card whose files cannot be read moves no feature
 * edit and is counted (`continuedFeatureReadFailureCount`).
 * @param {Omit<Parameters<typeof committedRecordIdentitySources>[0], 'sources'> & {
 *   pairs: readonly import('./record-draw-selection.js').ContinuedRecordPair[],
 *   sources: Pick<RecordIdentitySources, 'cards'>,
 *   runHelperOperation?: (operation: string, payload: ContinuedFeatureIdsPayload) => Promise<{ result?: unknown }>
 * }} committed `records` and `resources`: the committed request's; `cards`: the drawing's cards now.
 * @returns {Promise<import('./record-draw-selection.js').FeatureIdMoves>}
 */
export const continuedFeatureMoves = async ({ pairs, records, resources, sources, runHelperOperation = runDiagramHelperOperation, ...drawing }) => {
  /** @type {Map<string, Map<string, string>>} */
  const moves = new Map();
  for (const card of new Set(pairs.map((pair) => pair.card))) {
    const cardPairs = pairs.filter((pair) => pair.card === card);
    const record = records.find((entry) => requestRecordCard(String(entry.recordKey), sources.cards) === card);
    const ids = storedRecordSourceResourceIds(record?.source);
    const next = cardFilesNow(drawing, card).filter((file) => file);
    try {
      if (!record?.source || ids.length === 0 || next.length === 0) throw new Error('The card names no file to read.');
      const { table } = committedReadsOf(resources);
      const files = await Promise.all([
        ...ids.map((id) => helperInputFile('previous', createSessionResourceFileView(table, id))),
        ...next.map((file) => helperInputFile('next', /** @type {FileLike} */ (file)))
      ]);
      const { result } = await runHelperOperation(DIAGRAM_HELPER_OPERATIONS.CONTINUED_FEATURE_IDS, {
        previousKind: String(record.source.kind), nextKind: inputTypeSpec(drawing.inputType).sourceKind,
        pairs: cardPairs.map(({ previous, next: place }) => [previous, place]), files
      });
      if (!isContinuedFeatureIdsReply(result, cardPairs.length)) throw result;
      cardPairs.forEach(({ recordKey }, index) => moves.set(recordKey,
        new Map([...(moves.get(recordKey) ?? []), ...Object.entries(result.maps[index])])));
    } catch (error) {
      recordStructuralMetric('continuedFeatureReadFailureCount', 1, { card, error: String(error) });
    }
  }
  return moves;
};

/**
 * Where one Generate moves the per-feature edits (OV-1949, OV-4034): the record key moves (`recordKeyMoves`) from the
 * records the committed request drew (`committedRequestIdentities`) to those it draws (`next`), and the feature ID
 * moves of the records among them that continue as a new version of their accession (`continuedRecordPairs`,
 * `continuedFeatureMoves`), asked only when the drawing holds an edit of one feature (`featureEdited`,
 * `editsNameFeatures`). Every edit kind applies both (`movedRecordEdits`, `moveInstanceRuleRecords`,
 * `pruneUnmatchedFeatureOverrides`). A committed request whose identities the Generate did not keep (a Session Load)
 * reads them again and is counted (`recordIdentityFallbackCount`, OV-3846).
 * @param {Parameters<typeof committedRequestIdentities>[0] & {
 *   next: readonly import('./record-draw-selection.js').DrawnRecordIdentity[], unbound: ReadonlySet<string>,
 *   featureEdited: boolean, runHelperOperation?: Parameters<typeof continuedFeatureMoves>[0]['runHelperOperation']
 * }} generate `unbound`: the keys whose source the Generate replaces.
 * @returns {Promise<import('./record-draw-selection.js').EditMoves>}
 */
export const generateEditMoves = async ({ next, unbound, featureEdited, runHelperOperation, kept, ...committed }) => {
  if (!kept && committed.records.length > 0) recordStructuralMetric('recordIdentityFallbackCount');
  const { identities } = await committedRequestIdentities({ ...committed, kept });
  const pairs = featureEdited ? continuedRecordPairs(identities, next) : [];
  return {
    recordMoves: recordKeyMoves(identities, next, unbound),
    featureMoves: pairs.length > 0 ? await continuedFeatureMoves({ ...committed, pairs, runHelperOperation }) : new Map()
  };
};

/** @param {Readonly<InputTypeSpec>} spec The helper operation a failed read of this input names. */
export const inputRecordsOperation = (spec) => INPUT_RECORD_READERS[spec.sourceKind].operation;

/**
 * The drawing's cards with the record IDs of each, when its read of these
 * cards settled (`ready`, current); null while a read runs, failed or waits.
 * A card edit marks the cards a record-major Depth matrix stands for with
 * them (`c_depth_rows`).
 * @template Entry
 * @param {CircularDiscoveryDrawing<Entry & { uid: string, record_id: string }>} drawing
 * @returns {CircularCardMark[] | null}
 */
export const settledCircularCardMarks = (drawing) => {
  const discovery = circularDiscoveryForInput(drawing);
  if (!discovery.current || discovery.status !== 'ready') return null;
  return /** @type {CircularCardMark[]} */ (discovery.inputs.map(({ uid, primaryFile, pairedFile }) => ({
    uid, primaryFile, pairedFile, recordIds: discovery.records.filter((record) => record.uid === uid).map((record) => record.record_id)
  })));
};

/**
 * A Circular File card at one moment, with the record IDs of its files when they are known (`CircularCardMark`).
 * @template F
 * @typedef {{ uid: string, primaryFile: F | null, pairedFile: F | null, recordIds: readonly string[] | null }} CardRecordIds
 */
/**
 * The record IDs a card read now gives a mark: that card's, while it holds
 * the mark's files; else null.
 * @template F
 * @param {readonly CardRecordIds<F>[]} now @param {CardRecordIds<F>} mark
 */
const heldRecordIds = (now, mark) => now.find((card) => card.uid === mark.uid && card.primaryFile === mark.primaryFile
  && card.pairedFile === mark.pairedFile)?.recordIds ?? null;

/**
 * The record IDs of each of `marks`, in their order: the mark's own, else
 * (a Load) those read now of the card that holds the same files (`now`),
 * else those of its own files, read again. Null when a mark's files cannot
 * be read. The one reading of the records a record-major Depth matrix's rows
 * stand for: the read after a card edit (`circularDepthRowsAfterRead`) and
 * the question before a Replace read it here.
 * @template F
 * @param {{ marks: readonly CardRecordIds<F>[], now: readonly CardRecordIds<F>[],
 *   inputs: readonly import('./input-types.js').CircularSourceInput<F>[],
 *   fileOf: (file: F | null) => FileLike | null | undefined }} read
 *   `inputs`: the drawing's cards, whose input type reads a mark's files.
 * @returns {Promise<import('./record-draw-selection.js').CardRecords[] | null>}
 */
export const circularMarkRecords = async ({ marks, now, inputs, fileOf }) => {
  /** @type {import('./record-draw-selection.js').CardRecords[]} */
  const marked = [];
  for (const mark of marks) {
    let recordIds = mark.recordIds ?? heldRecordIds(now, mark);
    if (recordIds === null && inputs.length > 0) {
      // The same input type reads the files a card held then.
      const [own] = await readCircularSourceRecords([{ ...inputs[0], uid: mark.uid, primaryFile: mark.primaryFile, pairedFile: mark.pairedFile }], fileOf);
      recordIds = own.error === null ? own.records.map((record) => record.record_id) : null;
    }
    if (recordIds === null) return null;
    marked.push({ uid: mark.uid, recordIds });
  }
  return marked;
};

/** @param {readonly string[] | null} left @param {readonly string[]} right */
const sameRecordIds = (left, right) => left !== null && left.length === right.length && left.every((id, index) => id === right[index]);

/**
 * OV-2868: what a settled read of a drawing's cards makes of its record-major
 * Depth matrix. The rows stand for the records of `marks` (`c_depth_rows`, in
 * row order); after a card edit they follow their records to the cards read
 * now (`resliceCardRows`), from the records the drawing's committed request
 * drew (`committed`, read only when the cards changed), as the next Generate
 * moves the records' feature edits. A mark's record IDs are `circularMarkRecords`'s.
 * A settled read ends the marks: its caller clears them whenever this gives a
 * result, since marks null read as the cards as last read, the one form of
 * "the rows stand for the cards read" (OV-3706). Marks stay only while a read
 * is pending. Rows null: the rows stay as they are, because the cards did not
 * change or the rows cannot be placed (a file no longer readable, a committed file that cannot be read, or a matrix
 * whose rows are not those of its marks), and then Generate reports the
 * matrix. Null: nothing changes (no matrix, or no marks).
 * @param {{ matrix: DrawingInputFiles['c_depth'], marks: readonly CircularCardMark[] | null,
 *   inputs: readonly import('./input-types.js').CircularSourceInput<InputFileRef>[],
 *   records: readonly (readonly Pick<CircularListRecord, 'record_id'>[])[],
 *   fileOf: (file: InputFileRef | null) => FileLike | null | undefined,
 *   committed: () => Promise<import('./record-draw-selection.js').CommittedCardRecords> }} read
 *   `records`: the records read now of each card of `inputs`.
 * @returns {Promise<{ rows: (InputFileRef | null)[][] | null } | null>}
 */
export const circularDepthRowsAfterRead = async ({ matrix, marks, inputs, records, fileOf, committed }) => {
  if (!marks || !isRecordMajorDepthFileMatrix(matrix)) return null;
  const now = inputs.map(({ uid, primaryFile, pairedFile }, index) => ({
    uid, primaryFile, pairedFile, recordIds: records[index].map((record) => record.record_id)
  }));
  const unchanged = marks.length === now.length && marks.every((mark, index) => mark.uid === now[index].uid
    && heldRecordIds(now, mark) !== null && (mark.recordIds === null || sameRecordIds(mark.recordIds, now[index].recordIds)));
  if (unchanged) return { rows: null };
  const marked = await circularMarkRecords({ marks, now, inputs, fileOf });
  const rows = /** @type {(InputFileRef | null)[][]} */ (matrix);
  if (marked === null || marked.reduce((sum, card) => sum + card.recordIds.length, 0) !== rows.length) return { rows: null };
  return { rows: resliceCardRows(rows, marked, now, await committed(), () => /** @type {(InputFileRef | null)[]} */ ([])) };
};

/**
 * The one read of a Circular drawing's records: each source card read on its
 * own (the reader keeps each file's records), in card order, each record named
 * by its card (`uid`), its place in its file (`k`) and its identity. A card
 * whose read fails gives no records and its error (the reader's, unformatted);
 * the other cards still list theirs. Generate, Reload Records and the request
 * rebuilds outside the app (a Gallery publication) read through this (D-13).
 * @template F
 * @param {readonly import('./input-types.js').CircularSourceInput<F>[]} inputs `circularSourceInputs`
 * @param {(file: F | null) => FileLike | null | undefined} fileOf The File of a card's file.
 * @returns {Promise<{ records: CircularListRecord[], error: unknown }[]>}
 */
export const readCircularSourceRecords = (inputs, fileOf) => Promise.all(inputs.map(async ({ uid, spec, primaryFile, pairedFile }) => {
  try {
    const records = await discoverInputRecords(spec, fileOf(primaryFile), fileOf(pairedFile));
    return {
      records: records.map((entry, sourceIndex) => ({
        uid,
        k: sourceIndex + 1,
        identity: recordIdentity({ uid, sourceIndex, recordCount: records.length }),
        selector: `#${sourceIndex + 1}`,
        record_id: entry.recordId,
        record_length: entry.recordLength,
        detectedTopology: entry.detectedTopology
      })),
      error: null
    };
  } catch (error) {
    return { records: [], error };
  }
}));

/**
 * The selector a FASTA reader of a GFF3 and FASTA pair reads for a record selector. load_gff_fasta reads only the
 * records the GFF3 names, in FASTA order, while a FASTA reader reads every entry. So the automatic record (an empty
 * selector) and `#N` become the record ID the record list gives them (OV-1681). A record ID, a `#N` the list does
 * not hold, or a card without both files keeps its selector.
 * @param {{ gffFile: FileLike | null | undefined, fastaFile: FileLike | null | undefined, selector: string }} options
 * @returns {Promise<string>}
 */
export const gffFastaReaderSelector = async ({ gffFile, fastaFile, selector }) => {
  if ((selector && !selector.startsWith('#')) || !gffFile || !fastaFile) return selector;
  const records = await discoverGffFastaRecords({ gffFile, fastaFile });
  const record = selector ? records.find((entry) => entry.selector === selector) : records[0];
  return record?.recordId ?? selector;
};
