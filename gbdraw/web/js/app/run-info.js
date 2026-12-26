// @ts-check
import { normalizeUserFacingError, renderErrorText } from '../utils/error-normalization.js';
import {
  buildCircularTrackSlotSpec
} from './circular-track-slots.js';
import {
  circularRequestSlotsWithPlacedLanes,
  parseCircularTrackSlotSpec
} from '../services/circular-track-slot-model.js';
import {
  buildLinearTrackSlotSpec
} from './linear-track-slots.js';
import {
  parseLinearTrackSlotSpec,
  syncLinearSlotsFromAxisIndex
} from '../services/linear-track-slot-model.js';
import { countGenBankRecords } from '../services/genbank-header.js';
import { DEPTH_SERIES_DEFAULTS, SERIES_SETTINGS } from '../services/depth-track-state.js';
import { committedResourceReadNames, givenResourceFileNames } from '../services/loaded-resource-names.js';
import { identityScalePathForMode } from '../mode-profiles.js';
import { msg, numberText, t, tn } from '../utils/i18n.js';
import { errorText, errorValueText } from '../utils/error-text.js';
import { encodeAnnotationTable } from './annotations/table-codec.js';
import { base64ToBytes } from '../services/byte-utils.js';
import { recordKeyBelongsToRequest } from '../services/feature-placement.js';
import { namedFeatureInstance } from '../services/feature-selector.js';
import {
  cliRecordKey, expandedRecordKey, recordKeyExpansion
} from '../services/record-draw-selection.js';
import { recordOrderPlaces } from '../services/record-options.js';
import { SVG_SIZE_UNIT } from '../services/figure-size-form.js';
import { parseSpecificRules, serializeSpecificRules } from '../services/file-imports.js';
import { ruleSelectorRowId } from '../services/specific-color-rules.js';
import {
  CIRCULAR_SLOT_UNREAD_PARAM_KEYS,
  DEPTH_SERIES_FLAGS,
  FEATURE_DENSITY_TRACK_WORDS,
  FEATURE_INSTANCE_SEPARATOR,
  GC_SERIES_FLAGS,
  LINEAR_SLOT_UNREAD_PARAM_KEYS,
  LOSATP_NO_SEARCH_MODE,
  PROTEIN_COMPARISON_FLAGS,
  RECORD_SOURCE_FILES
} from '../contracts/schema.generated.js';
import { isResourceBackedCanonicalComparison } from '../services/canonical-comparisons.js';
import { storedProteinResultMode } from '../services/imported-comparison-intent.js';
import { storedComparisonSetting } from '../services/losat-normalization.js';
import { inputSequenceSource, inputTypeOfSourceKind, recordSourceFilesOf } from '../services/input-types.js';
import { LINEAR_WRAP_LENGTH_PATH, wrapFormValue } from '../services/linear-wrap-form.js';
import { unitRecordsOf } from '../services/linear-units.js';
import { LEGEND_EDIT_CONFIG_PATHS } from '../services/legend-draft-rows.js';
/** @import { CanonicalCircularLayout, CanonicalCircularTrackOptions, CanonicalCircularTrackSlot, CanonicalColorOptions, CanonicalFeatureDensityTrack, CanonicalFeatureOverride, CanonicalLinearDepthTrack, CanonicalLinearLayout, CanonicalLinearTrackOptions, CanonicalLinearTrackSlot, CanonicalComparison, CanonicalGeneratedProteinComparison, CanonicalNucleotideBlastComparison, CanonicalRecord, CanonicalRenderRequest } from '../contracts/request.generated.js' */
/** @import { LinearTrackSlot } from '../services/linear-track-slot-model.js' */
/** @import { LinearUnitRecord, LinearUnitRecords } from '../services/linear-units.js' */
/** @import { LosatCacheRuntime, RawLosatCacheEntry } from '../services/losat-cache.js' */
/** @import { LosatCacheInfoEntry } from '../services/losat-cache.js' */
/** @import { ErrorTextList, ErrorTextPart } from '../utils/error-normalization.js' */
/** @import { RecordPlace, RecordPlaceInput } from '../contracts/card-windows.generated.js' */
/** @import { SessionCliInvocation } from '../contracts/session.generated.js' */

/**
 * @typedef {{ path?: unknown, name?: unknown, kind?: unknown, slot?: unknown, keepsName?: unknown }} FileMetadataInput One file's metadata as a caller supplies it.
 * @typedef {Map<unknown, FileMetadataInput> | (FileMetadataInput | [unknown, FileMetadataInput] | null)[] | Record<string, FileMetadataInput> | null | undefined} FileMetadataSource
 * @typedef {{ path: string, name: string, kind: 'generated' | 'uploaded', slot: string, resourceId?: string, keepsName?: true }} RecipeFileMetadata
 *   `keepsName`: the CLI reads a meaning from the file's whole name (`RecipeResourcePathOptions.keepName`): the visible
 *   names keep it, as they keep an uploaded file's, and a second file of that name makes the recipe unavailable.
 * @typedef {(path: string) => string} FinalNameForPath The visible name allocated to a generated file's path.
 * @typedef {{ path: string, name: string, slot: string, data?: string | Uint8Array, buildData?: (finalNameForPath: FinalNameForPath) => string | Uint8Array, resourceId?: string }} RecipeGeneratedFile
 * @typedef {(resourceId: string, kind: 'genbank' | 'fasta') => number | Promise<number>} ResourceRecordCounter
 * @typedef {(resourceId: string) => string | Promise<string>} ResourceTextReader
 * @typedef {(resourceId: string) => Promise<Uint8Array | null>} ResourceFileBytesReader The bytes a File holds for a
 *   resource whose descriptor holds none (a File Generate described), as stored (a gzip input unexpanded), else null.
 * @typedef {{ source?: boolean, fallback?: string, slot?: string, nameHintSlot?: string, ownName?: boolean, keepName?: boolean }} RecipeResourcePathOptions
 *   `ownName`: a resource that its Web files do not name keeps the name Load reads it by (its stored name without
 *   the "<ID>-" prefix, with its suffix, which a reader may read the file's format from) before the hints and the
 *   fallback. A suffix the visible names add on a collision keeps the name's extension (`suffixedFilename`).
 *   `keepName`: the CLI reads a meaning from the file's whole name (an unlabeled ring's label), so a file that has the
 *   name Load reads it by keeps it among the visible names (`RecipeFileMetadata.keepsName`).
 * @typedef {object} RecipeFiles The files a recipe names, by visible name and resource.
 * @property {(resourceId: unknown, options?: RecipeResourcePathOptions) => string} resourcePath
 * @property {(resourceId: unknown) => boolean} keepsReadName Whether the file `resourcePath` named for a resource has
 *   the name Load reads the resource by; else the CLI may read another meaning from its name (a depth format, a ring
 *   label), and the recipe states that meaning or is unavailable.
 * @property {(nameRaw: unknown, data: string | ((finalNameForPath: FinalNameForPath) => string), slot: string | undefined) => string} generatedTextPath
 * @property {(path: string) => string} visibleName
 * @property {(resourceId: unknown, kind: 'genbank' | 'fasta') => Promise<number>} resourceRecordCount
 * @property {Map<string, RecipeFileMetadata>} fileMetadata
 * @property {RecipeGeneratedFile[]} generatedFiles
 * @typedef {{ schema: number, consumedPaths: Set<string>, metadataPaths: Set<string> }} RecipeCoverage The semantic fields of a request, by path.
 * @typedef {{ kind: CanonicalRecord['source']['kind'], ids: string[], options: readonly CliSourceOption[], extensions: readonly string[], countFormat: 'genbank' | 'fasta' }} SourceSpec
 *   The resource ids that one record needs, in source order, the CLI option and the fallback file extension of each,
 *   and the format its records are counted in.
 * @typedef {{ path: string, name: string, slot: string }} RecipeHelperFile A file the recipe or the replay needs beside the uploaded inputs.
 * @typedef {{ program: string, kind: string, version: string | null, source: string, path: string | null }} SavedLosatRuntime
 * @typedef {SavedLosatRuntime & { text: string, textParts: ErrorTextPart[] }} LosatRuntimeLine A runtime record and its line: the English `text` and the parts it is made of.
 * @typedef {object} SourceRecipe
 * @property {boolean} available
 * @property {'circular' | 'linear'} mode
 * @property {string[]} args
 * @property {Map<string, RecipeFileMetadata>} fileMetadata
 * @property {RecipeGeneratedFile[]} generatedFiles
 * @property {{ schema: number, consumedPaths: string[], metadataPaths: string[] } | null} semanticCoverage
 * @property {string} unavailableReason
 * @property {ErrorTextPart[]} unavailableReasonParts the parts `unavailableReason` is made of; empty when available
 */

const SAFE_SHELL_TOKEN_RE = /^[A-Za-z0-9_@%+=:,./-]+$/;

// The Run info texts (OV-1678) are kept as text parts (`ErrorTextPart`, each
// text marked with `msg`): the Run info stores the English text they make
// (`renderErrorText`), the same in every UI language, beside the parts, and the
// Run info tab shows the parts with `errorText` in the UI language.
const RECIPE_UNAVAILABLE = msg('Source recipe unavailable.');

// Why no Source recipe is available: "Source recipe unavailable: {reason}",
// with `reason` one clause marked with `msg`.
/**
 * @param {ErrorTextPart} reason
 * @returns {ErrorTextPart[]}
 */
const unavailableParts = (reason) => [{ text: msg('Source recipe unavailable: {reason}'), params: { reason } }];

class SourceRecipeUnavailable extends Error {
  /** @param {ErrorTextPart} reason */
  constructor(reason) {
    const parts = unavailableParts(reason);
    super(renderErrorText(parts));
    /** @type {ErrorTextPart[]} */
    this.parts = parts;
  }
}

/**
 * @param {string} text a clause marked with `msg`
 * @param {Readonly<Record<string, string | number>>} [params]
 */
const recipeUnavailable = (text, params) => new SourceRecipeUnavailable(params ? { text, params } : { text });

// identityTableUnavailable assigns the reason after construction.
/** @typedef {{ tableReason?: ErrorTextPart }} Reasoned */

/** @param {unknown} value */
const normalizePath = (value) => String(value ?? '').trim();

/**
 * @param {any} value
 * @returns {value is Record<string, any>}
 */
const isPlainObject = (value) => Boolean(
  value && typeof value === 'object' && !Array.isArray(value)
);

/**
 * A name as a recipe file can carry it: the recipe's files become ZIP entries and command-line paths, so a file name
 * keeps the text after its last folder separator, without control characters or spaces at the ends, and is never
 * '.' or '..' ('' when nothing remains). A read name it changes may mean another thing to the CLI
 * (`RecipeFiles.keepsReadName`).
 * @param {unknown} value
 */
const recipeFileLeaf = (value) => {
  // `split` always returns at least one element, so `pop` returns a string.
  const name = /** @type {string} */ (String(value || '')
    .replace(/\\/g, '/')
    .split('/')
    .pop())
    .replace(/[\u0000-\u001f\u007f]/g, '')
    .trim();
  return name && name !== '.' && name !== '..' ? name : '';
};

/**
 * Whether the CLI reads a recipe file's `name` as the Web reads the file's `readName`: the same name, or the name
 * without the spaces at its ends (`recipeFileLeaf`), which Python's name rules (the depth format, a ring's label)
 * do not read either (`str.strip`), U+FEFF aside, which `trim` removes and `str.strip` keeps.
 * @param {string} name
 * @param {string} readName
 */
const readsAsReadName = (name, readName) => name === readName
  || (name === readName.trim() && !/^\s*\uFEFF|\uFEFF\s*$/.test(readName));

/** @param {unknown} path */
const fallbackNameFromPath = (path) => {
  const name = normalizePath(path).split('/').filter(Boolean).pop();
  return name || 'file';
};

/** @param {FileMetadataSource} fileMetadata */
const normalizeMetadataEntries = (fileMetadata) => {
  if (!fileMetadata) return [];
  if (fileMetadata instanceof Map) return Array.from(fileMetadata.entries());
  if (Array.isArray(fileMetadata)) {
    // `filter(Boolean)` drops the `null` entries, which leaves only [path, entry] pairs.
    return /** @type {[unknown, FileMetadataInput][]} */ (fileMetadata
      .map((entry) => {
        if (Array.isArray(entry) && entry.length >= 2) return [entry[0], entry[1]];
        // A one-item array also reaches here; it has no `path`, which reads as undefined.
        if (entry && typeof entry === 'object') return [/** @type {FileMetadataInput} */ (entry).path, entry];
        return null;
      })
      .filter(Boolean));
  }
  if (typeof fileMetadata === 'object') return Object.entries(fileMetadata);
  return [];
};

/** @param {FileMetadataSource} fileMetadata */
const normalizeFileMetadata = (fileMetadata) => {
  /** @type {Map<string, RecipeFileMetadata>} */
  const map = new Map();
  normalizeMetadataEntries(fileMetadata).forEach(([pathRaw, entryRaw]) => {
    const path = normalizePath(pathRaw || entryRaw?.path);
    if (!path) return;
    const entry = entryRaw && typeof entryRaw === 'object' ? entryRaw : {};
    const name = String(entry.name || fallbackNameFromPath(path)).trim() || fallbackNameFromPath(path);
    const kind = String(entry.kind || '').trim() === 'generated' ? 'generated' : 'uploaded';
    const slot = String(entry.slot || '').trim();
    map.set(path, {
      path,
      name,
      kind,
      slot,
      ...(entry.keepsName === true ? { keepsName: /** @type {const} */ (true) } : {})
    });
  });
  return map;
};

/** @param {unknown} name */
const filenameCollisionKey = (name) => String(name || '')
  .replace(/[A-Z]/g, (letter) => letter.toLowerCase());

/**
 * @param {string} name
 * @param {number} suffix
 */
const suffixedFilename = (name, suffix) => {
  // A compressed file keeps its whole extension (x.bed.gz -> x-2.bed.gz), and a name that is only an extension keeps
  // it too (.bed -> -2.bed): the CLI reads a `.bed`/`.bed.gz` name under Auto as BED, as the request's decoder reads
  // the resource's name.
  const compressedDot = /\.gz$/i.test(name) ? name.lastIndexOf('.', name.length - 4) : -1;
  const dot = compressedDot >= 0 ? compressedDot : name.lastIndexOf('.');
  return dot >= 0
    ? `${name.slice(0, dot)}-${suffix}${name.slice(dot)}`
    : `${name}-${suffix}`;
};

/**
 * @param {{ sourceMetadata: Map<string, RecipeFileMetadata>, exactMetadata: Map<string, RecipeFileMetadata>, sourceAvailable: boolean }} options
 */
const allocateVisibleFilenames = ({ sourceMetadata, exactMetadata, sourceAvailable }) => {
  const source = new Map(Array.from(sourceMetadata, ([path, entry]) => [path, { ...entry }]));
  const exact = new Map(Array.from(exactMetadata, ([path, entry]) => [path, { ...entry }]));
  const used = new Map();
  /**
   * @param {string} namespace
   * @param {string} path
   * @param {RecipeFileMetadata} entry
   */
  const reserveFixed = (namespace, path, entry) => {
    const name = recipeFileLeaf(entry.name);
    if (!name) {
      throw recipeUnavailable(msg('an uploaded input has no safe visible filename.'));
    }
    const key = filenameCollisionKey(name);
    const owner = `${namespace}:${path}`;
    if (used.has(key) && used.get(key) !== owner) {
      throw recipeUnavailable(entry.kind === 'generated'
        ? msg('multiple required files use the visible filename "{name}".')
        : msg('multiple uploaded inputs use the visible filename "{name}".'), { name });
    }
    entry.name = name;
    used.set(key, owner);
  };
  /**
   * @param {string} namespace
   * @param {string} path
   * @param {RecipeFileMetadata} entry
   * @param {number} index
   */
  const reserveGenerated = (namespace, path, entry, index) => {
    const base = recipeFileLeaf(entry.name) || recipeFileLeaf(path) || `helper-${index}`;
    let name = base;
    let suffix = 2;
    while (used.has(filenameCollisionKey(name))) {
      name = suffixedFilename(base, suffix);
      suffix += 1;
    }
    entry.name = name;
    used.set(filenameCollisionKey(name), `${namespace}:${path}`);
  };

  /** @type {Array<[string, Map<string, RecipeFileMetadata>]>} */
  const namespaces = sourceAvailable ? [['source', source], ['exact', exact]] : [['exact', exact]];
  namespaces.forEach(([namespace, metadata]) => metadata.forEach((entry, path) => {
    if (entry.kind !== 'generated') reserveFixed(namespace, path, entry);
  }));
  // A generated file whose whole name the CLI reads keeps it too; the other generated files take a suffix.
  namespaces.forEach(([namespace, metadata]) => metadata.forEach((entry, path) => {
    if (entry.kind === 'generated' && entry.keepsName) reserveFixed(namespace, path, entry);
  }));
  let generatedIndex = 0;
  namespaces.forEach(([namespace, metadata]) => metadata.forEach((entry, path) => {
    if (entry.kind !== 'generated' || entry.keepsName) return;
    generatedIndex += 1;
    reserveGenerated(namespace, path, entry, generatedIndex);
  }));
  return { source, exact };
};

/**
 * The helper files a note names and how many they are: up to three file names,
 * listed as the UI language lists items, then how many more (`listWithMoreText`
 * through the list's `more`). Each file has a name: its own, else the last part
 * of its path (`fallbackNameFromPath`). The count is the files the note names
 * (one name each), which chooses its one or several wording.
 * @typedef {{ files: ErrorTextList, count: number }} HelperFileList
 */
/** The file names a note lists before how many more. */
const HELPER_FILE_NAMES_SHOWN = 3;
/**
 * @param {readonly { name?: unknown, path?: unknown }[] | null | undefined} files
 * @returns {HelperFileList}
 */
const helperFileList = (files) => {
  const listed = Array.isArray(files) ? files : [];
  const names = Array.from(new Set(listed.map((file) => String(file?.name ?? '').trim() || fallbackNameFromPath(file?.path))));
  const more = names.length - HELPER_FILE_NAMES_SHOWN;
  return { files: more > 0 ? { items: names.slice(0, HELPER_FILE_NAMES_SHOWN), more } : { items: names }, count: names.length };
};

/** @param {unknown} selector */
const selectorText = (selector) => {
  if (!isPlainObject(selector)) return '';
  if (selector.kind === 'recordId') return String(selector.value || '').trim();
  if (selector.kind === 'recordIndex') {
    const index = Number(selector.index);
    return Number.isInteger(index) && index >= 0 ? `#${index + 1}` : '';
  }
  return '';
};

/** @param {unknown} value */
const tsvCell = (value) => {
  const text = String(value ?? '');
  return /[\t\r\n"]/.test(text) ? `"${text.replaceAll('"', '""')}"` : text;
};

/**
 * @param {readonly string[]} columns
 * @param {readonly Record<string, unknown>[]} rows
 */
const tsv = (columns, rows) => `${[
  columns.join('\t'),
  ...rows.map((row) => columns.map((column) => tsvCell(row[column])).join('\t'))
].join('\n')}\n`;

// An identity table that cannot carry a row: the Source recipe is unavailable,
// and Export Feature Edits TSV reports the reason.
/** @param {string} text a clause marked with `msg` */
const identityTableUnavailable = (text) => Object.assign(new SourceRecipeUnavailable({ text }), { tableReason: { text } });

/**
 * The request records a record key names, as the CLI numbers its record
 * inputs: the position n (an identity table's `#n`, the CLI record key
 * `CLI_RECORD_KEY_PREFIX` n) and the `:<k>` of a record that an ALL input
 * expands to (empty otherwise; `recordKeyBelongsToRequest`).
 * @typedef {{ position: number, expansion: number | null }} RequestRecordPosition
 */
/**
 * The CLI positions of each request record (`CliPositions`): one, or one per drawn record when the records table
 * writes a placed file drawn whole as a row per record (`appendInputArgs`).
 * @typedef {readonly (readonly number[])[]} CliPositions
 */
/**
 * @param {CanonicalRenderRequest} renderRequest
 * @param {string} recordKey
 * @param {boolean} [anyCase] Compare the keys without letter case, as a color rule's pattern does.
 * @param {CliPositions | null} [cliPositions] Without them, record n is the CLI's n-th record input.
 * @returns {RequestRecordPosition[]}
 */
const requestRecordsOf = (renderRequest, recordKey, anyCase = false, cliPositions = null) => {
  const fold = (/** @type {string} */ key) => (anyCase ? key.toLowerCase() : key);
  return renderRequest.records.flatMap((record, index) => {
    if (!recordKeyBelongsToRequest(fold(recordKey), [{ ...record, recordKey: fold(record.recordKey) }])) return [];
    const expansion = recordKeyExpansion(fold(recordKey), fold(record.recordKey));
    const positions = cliPositions?.[index] ?? [index + 1];
    if (positions.length === 1) return [{ position: positions[0], expansion }];
    // A record written as a table row per drawn record: its `<key>:<k>` is the k-th row, a CLI input of its own.
    if (expansion === null) return positions.map((position) => ({ position, expansion: null }));
    const position = positions[expansion - 1];
    return position === undefined ? [] : [{ position, expansion: null }];
  });
};

// R12: identity-table rows must read back as the same rows through the CLI's one
// reader (gbdraw/features/source.py::read_identity_table trims every cell except
// label_text). hash=<biologicalFeatureId> names exactly one source feature; a bare
// value would match the shared hash of identical features.
/**
 * @param {CanonicalRenderRequest} renderRequest
 * @param {{ recordKey: string, biologicalFeatureId: string }} row
 * @param {'placement' | 'feature edit'} kind
 * @param {CliPositions | null} [cliPositions] See `requestRecordsOf`.
 */
const identityTableCells = (renderRequest, row, kind, cliPositions = null) => {
  const [record] = requestRecordsOf(renderRequest, row.recordKey, false, cliPositions);
  const id = row.biologicalFeatureId;
  if (!record || record.expansion !== null || typeof id !== 'string' || !id || id !== id.trim() || /[\t\r\n\0]/.test(id)) {
    throw identityTableUnavailable(kind === 'placement'
      ? msg('a placement names a feature identity that no table row can carry.')
      : msg('a feature edit names a feature identity that no table row can carry.'));
  }
  return { record: `#${record.position}`, feature_selector: `hash=${id}` };
};

// PD-OI-069 revision 2: a "This feature only" `hash` row names one feature
// instance, `<feature id>` and `<record key>` joined by
// FEATURE_INSTANCE_SEPARATOR, which Python matches whole whether the row is
// written bare or as an exact pattern (`namedFeatureInstance`, which also
// composes the new value). The CLI keys its n-th record input
// CLI_RECORD_KEY_PREFIX n, and `<that key>:<k>` for the k-th record of an input
// that expands (gbdraw/api/record_planning.py), as `cliRecordKey` and
// `expandedRecordKey` compose them, so the recipe's table names that key. A row
// whose record this render does not draw colors nothing and stays out of the
// table. The order of the parts copies Python's (a twin: feature_instance,
// resolve_record_inputs); the CLI runs in tests/web/run-info.test.mjs pin it. Another `hash` pattern
// with the separator matches instances by the Web's record keys, which the CLI
// does not have (R12). A rule's Legend row is keyed by its selector
// (`ruleRowId`), so a renamed row's key moves with it (`rowMoves`), and its
// Legend edits follow it to the row the CLI draws.
/**
 * The selector row id (`ruleSelectorRowId`) of each rule the recipe's table renames, with its id in that table.
 * @typedef {ReadonlyMap<string, string>} CliLegendRowMoves
 */
/**
 * @param {CanonicalRenderRequest} renderRequest
 * @param {string} text The Web's specific color table (`serializeSpecificRules`).
 * @param {CliPositions} cliPositions See `requestRecordsOf`.
 * @returns {{ table: string | null, rowMoves: CliLegendRowMoves }} The table to write ('' for no row), or null when
 *   no row changes, and the moved row ids.
 */
const cliSpecificColorTable = (renderRequest, text, cliPositions) => {
  let changed = false;
  /** @type {Map<string, string>} */
  const rowMoves = new Map();
  const rules = parseSpecificRules(text).rules.flatMap((rule) => {
    const named = namedFeatureInstance(rule);
    if (!named) {
      if (rule.qual.toLowerCase() === 'hash' && rule.val.includes(FEATURE_INSTANCE_SEPARATOR)) {
        throw recipeUnavailable(msg('a feature color rule names feature instances by a pattern that the CLI record keys cannot carry.'));
      }
      return [rule];
    }
    const records = requestRecordsOf(renderRequest, named.recordKey, true, cliPositions);
    if (records.length > 1) {
      throw recipeUnavailable(msg('a feature color rule names feature instances by a pattern that the CLI record keys cannot carry.'));
    }
    changed = true;
    return records.map(({ position, expansion }) => {
      const renamed = { ...rule, val: named.renamed(expandedRecordKey(cliRecordKey(position), expansion), 'exact') };
      rowMoves.set(ruleSelectorRowId(rule), ruleSelectorRowId(renamed));
      return renamed;
    });
  });
  return { table: changed ? serializeSpecificRules(rules) : null, rowMoves };
};

// The key the CLI's Legend gives the row of Legend row key `key`: a rule row the recipe's table renames
// (`cliSpecificColorTable`) takes its renamed selector, with the `@<type>` of a row of a rule for every type in the
// type color value; any other key stays.
/** @param {CliLegendRowMoves} moves @returns {(key: unknown) => unknown} */
const cliLegendRowKey = (moves) => (key) => {
  if (typeof key !== 'string' || moves.size === 0) return key;
  const whole = moves.get(key);
  if (whole !== undefined) return whole;
  const typed = key.lastIndexOf(']@');
  const moved = typed < 0 ? undefined : moves.get(key.slice(0, typed + 1));
  return moved === undefined ? key : `${moved}${key.slice(typed + 1)}`;
};

// The Legend row edit leaves of a request's config overrides (`take` reads each one), keyed as the CLI's Legend
// keys the rows (`cliLegendRowKey`).
/** @param {(path: string) => unknown} take @param {CliLegendRowMoves} moves */
const cliLegendRowLeaves = (take, moves) => {
  const cliKey = cliLegendRowKey(moves);
  /** @param {unknown} keys */
  const cliKeys = (keys) => (Array.isArray(keys) ? keys.map(cliKey) : keys);
  const names = take(LEGEND_EDIT_CONFIG_PATHS.rowNames);
  return {
    names: Array.isArray(names) ? names.map((pair) => (Array.isArray(pair) ? [cliKey(pair[0]), ...pair.slice(1)] : pair)) : names,
    hidden: cliKeys(take(LEGEND_EDIT_CONFIG_PATHS.hiddenRows)),
    order: cliKeys(take(LEGEND_EDIT_CONFIG_PATHS.rowOrder))
  };
};

// gbdraw/features/overrides.py::FEATURE_OVERRIDE_TABLE_COLUMNS
const FEATURE_OVERRIDE_TABLE_COLUMNS = [
  'record', 'feature_selector', 'feature_visibility', 'label_visibility', 'label_text'
];
/**
 * @param {CanonicalRenderRequest} renderRequest
 * @param {CanonicalFeatureOverride} row
 */
const featureOverrideTableRow = (renderRequest, row) => {
  const cells = identityTableCells(renderRequest, row, 'feature edit');
  const { featureVisibility: feature, labelVisibility: label, labelText: text } = row;
  if (![null, 'on', 'off', 'exclude_matching'].includes(feature) || ![null, 'on', 'off'].includes(label)
    || (text !== null && (typeof text !== 'string' || !text.trim() || /[\t\r\n\0]/.test(text)))
    || (feature === null && label === null && text === null)) {
    throw identityTableUnavailable(msg('a feature edit has a value that the Feature Edits TSV cannot carry.'));
  }
  return { ...cells, feature_visibility: feature ?? '', label_visibility: label ?? '', label_text: text ?? '' };
};
/**
 * @param {CanonicalRenderRequest} renderRequest
 * @param {readonly CanonicalFeatureOverride[]} rows
 */
const featureOverrideTable = (renderRequest, rows) => tsv(
  FEATURE_OVERRIDE_TABLE_COLUMNS, rows.map((row) => featureOverrideTableRow(renderRequest, row))
);

/** @param {Map<string, string> | Record<string, string> | null | undefined} hints */
const normalizeNameHints = (hints) => new Map(
  hints instanceof Map
    ? hints
    : (isPlainObject(hints) ? Object.entries(hints) : [])
);

/** @param {unknown} descriptor */
const resourceBytes = (descriptor) => {
  if (!isPlainObject(descriptor)) return null;
  if (descriptor.encoding === 'base64' && typeof descriptor.data === 'string') {
    return base64ToBytes(descriptor.data);
  }
  if (descriptor.encoding === 'utf8' && typeof descriptor.data === 'string') {
    return new TextEncoder().encode(descriptor.data);
  }
  return null;
};

/**
 * The text of the bytes a resource descriptor holds ('' when it holds none).
 * @param {Record<string, unknown> | null | undefined} resources
 * @param {string} resourceId
 */
const descriptorText = (resources, resourceId) => {
  const bytes = resourceBytes(isPlainObject(resources) ? resources[resourceId] : null);
  return bytes ? new TextDecoder().decode(bytes) : '';
};

/**
 * @param {Record<string, unknown> | null | undefined} resources
 * @param {Record<string, unknown> | null | undefined} webFiles
 * @param {Map<string, string> | null | undefined} generatedFileNameHints
 * @param {ResourceRecordCounter | null | undefined} readResourceRecordCount
 * @returns {RecipeFiles}
 */
const createRecipeFiles = (resources, webFiles, generatedFileNameHints, readResourceRecordCount) => {
  const descriptors = isPlainObject(resources) ? resources : {};
  // Each file is named by the name Load reads it by (binding name, else original name, else stored name).
  const givenName = givenResourceFileNames(webFiles);
  const readName = committedResourceReadNames({ webFiles, resources: descriptors });
  /** @type {Set<string>} The resources whose recipe file has the name Load reads them by. */
  const readNamesKept = new Set();
  const generatedNames = normalizeNameHints(generatedFileNameHints);
  /** @type {Map<string, RecipeFileMetadata>} */
  const fileMetadata = new Map();
  /** @type {RecipeGeneratedFile[]} */
  const generatedFiles = [];
  /** @type {Map<string, string>} */
  const pathsByResourceId = new Map();
  /** @type {Map<string, string>} */
  const visibleNameOwners = new Map();
  /** @type {Map<string, number>} */
  const recordCountCache = new Map();
  let generatedIndex = 0;

  /**
   * @param {string} name
   * @param {string} owner
   */
  const reserveName = (name, owner) => {
    const collisionKey = name.replace(/[A-Z]/g, (letter) => letter.toLowerCase());
    const existing = visibleNameOwners.get(collisionKey);
    if (existing && existing !== owner) {
      throw recipeUnavailable(msg('multiple required files use the visible filename "{name}".'), { name });
    }
    visibleNameOwners.set(collisionKey, owner);
  };

  /**
   * @param {unknown} resourceIdRaw
   * @param {RecipeResourcePathOptions} [options]
   * @returns {string}
   */
  const resourcePath = (resourceIdRaw, {
    source = false,
    fallback = 'helper.tsv',
    slot = '',
    nameHintSlot = '',
    ownName = false,
    keepName = false
  } = {}) => {
    const resourceId = String(resourceIdRaw || '').trim();
    const descriptor = descriptors[resourceId];
    if (!resourceId || !isPlainObject(descriptor)) {
      throw recipeUnavailable(msg('canonical resource "{resource}" is unavailable.'), { resource: resourceId || '(missing)' });
    }
    // `has` holds, so the entry is a string.
    if (pathsByResourceId.has(resourceId)) return /** @type {string} */ (pathsByResourceId.get(resourceId));

    const originalName = recipeFileLeaf(givenName(resourceId));
    if (source && !originalName) {
      throw recipeUnavailable(msg('this session does not contain sufficient source-file provenance.'));
    }
    const generated = !originalName;
    const name = originalName || recipeFileLeaf(
      (ownName ? readName(resourceId) : '') || generatedNames.get(resourceId) || generatedNames.get(nameHintSlot) || fallback
    );
    if (!name) {
      throw recipeUnavailable(msg('a generated helper has no trustworthy visible filename.'));
    }
    if (!generated) reserveName(name, resourceId);
    const path = `/run-info-resource-${resourceId}`;
    const resolvedSlot = generated
      ? (slot || `generatedFiles.source_recipe.${resourceId}`)
      : `resources.${resourceId}`;
    const keepsReadName = readsAsReadName(name, readName(resourceId));
    fileMetadata.set(path, {
      path,
      name,
      slot: resolvedSlot,
      kind: generated ? 'generated' : 'uploaded',
      resourceId,
      ...(keepName && keepsReadName ? { keepsName: /** @type {const} */ (true) } : {})
    });
    if (generated) {
      // Bytes a File holds are read when the recipe is complete (`readGeneratedFileBytes`).
      const data = resourceBytes(descriptor);
      generatedFiles.push(data ? { path, name, slot: resolvedSlot, data } : { path, name, slot: resolvedSlot, resourceId });
    }
    if (keepsReadName) readNamesKept.add(resourceId);
    pathsByResourceId.set(resourceId, path);
    return path;
  };

  /**
   * @param {unknown} nameRaw
   * @param {string | ((finalNameForPath: FinalNameForPath) => string)} data
   * @param {string | undefined} slot
   */
  const generatedTextPath = (nameRaw, data, slot) => {
    generatedIndex += 1;
    const name = recipeFileLeaf(nameRaw) || `helper-${generatedIndex}.tsv`;
    const path = `/run-info-generated-${generatedIndex}`;
    const resolvedSlot = slot || `generatedFiles.source_recipe.helper_${generatedIndex}`;
    fileMetadata.set(path, { path, name, slot: resolvedSlot, kind: 'generated' });
    generatedFiles.push({
      path,
      name,
      slot: resolvedSlot,
      ...(typeof data === 'function'
        ? { buildData: data }
        : { data: String(data ?? '') })
    });
    return path;
  };

  /** @param {string} path */
  const visibleName = (path) => fileMetadata.get(path)?.name || fallbackNameFromPath(path);
  /**
   * @param {unknown} resourceIdRaw
   * @param {'genbank' | 'fasta'} kind
   * @returns {Promise<number>}
   */
  const resourceRecordCount = async (resourceIdRaw, kind) => {
    const resourceId = String(resourceIdRaw || '').trim();
    const cacheKey = `${resourceId}:${kind}`;
    // `has` holds, so the entry is a number.
    if (recordCountCache.has(cacheKey)) return /** @type {number} */ (recordCountCache.get(cacheKey));
    let count;
    if (typeof readResourceRecordCount === 'function') {
      count = await readResourceRecordCount(resourceId, kind);
    } else {
      const text = descriptorText(descriptors, resourceId);
      count = kind === 'genbank'
        ? countGenBankRecords(text)
        : (text.match(/^>/gm) || []).length;
    }
    recordCountCache.set(cacheKey, count);
    return count;
  };
  return {
    resourcePath,
    keepsReadName: (resourceId) => readNamesKept.has(String(resourceId || '').trim()),
    generatedTextPath,
    visibleName,
    resourceRecordCount,
    fileMetadata,
    generatedFiles
  };
};

const DIAGRAM_OPTION_FIELDS = new Set([
  'configOverrides', 'tracks', 'output', 'colors', 'selectedFeaturesSet', 'featureShapes',
  'dinucleotide', 'window', 'step', 'depthWindow', 'depthStep', 'depthTracks', 'featureDensityTracks',
  'plotTitle', 'plotTitleFontSize', 'evalue', 'bitscore', 'identity', 'alignmentLength',
  'featureVisibilityTableFile', 'labelWhitelistFile', 'qualifierPriorityFile',
  'qualifierPriorityTable', 'labelOverrideFile', 'annotations', 'pairwiseMatchStyle',
  'keepFullDefinitionWithPlotTitle', 'species', 'strain', 'conservationBlastFiles',
  'conservationFastaFiles', 'conservationReference', 'conservationLabels',
  'conservationColors', 'conservationRingWidth', 'conservationRingGap'
]);

/**
 * @param {RecipeCoverage} coverage
 * @param {unknown} value
 * @param {string} path
 * @param {Iterable<string>} projected
 * @param {Iterable<string>} [metadata]
 */
const coverObject = (coverage, value, path, projected, metadata = []) => {
  if (!isPlainObject(value)) {
    throw recipeUnavailable(msg('semantic field "{field}" is malformed.'), { field: path });
  }
  const projectedKeys = new Set(projected);
  const metadataKeys = new Set(metadata);
  Object.keys(value).forEach((key) => {
    const fieldPath = path ? `${path}.${key}` : key;
    if (projectedKeys.has(key)) coverage.consumedPaths.add(fieldPath);
    else if (metadataKeys.has(key)) coverage.metadataPaths.add(fieldPath);
    else {
      throw recipeUnavailable(msg('semantic field "{field}" has no current CLI projection.'), { field: fieldPath });
    }
  });
};

/**
 * @param {RecipeCoverage} coverage
 * @param {unknown} value
 * @param {string} path
 */
const coverResourceRef = (coverage, value, path) => {
  if (value === null || value === undefined) return;
  coverObject(coverage, value, path, ['resourceId', 'representation']);
};

/**
 * @param {RecipeCoverage} coverage
 * @param {unknown} value
 * @param {string} path
 */
const coverTrackScalar = (coverage, value, path) => {
  if (isPlainObject(value)) coverObject(coverage, value, path, ['value', 'unit']);
};

/**
 * @param {RecipeCoverage} coverage
 * @param {Partial<CanonicalCircularTrackOptions> | Partial<CanonicalLinearTrackOptions>} tracks
 * @param {CanonicalRenderRequest['mode']} mode
 */
const coverTrackSlots = (coverage, tracks, mode) => {
  coverObject(coverage, tracks, 'diagramOptions.tracks', [
    'circularTrackSlots', 'circularTrackAxisIndex', 'linearTrackSlots',
    'linearTrackAxisIndex', 'centerReservedRadius'
  ]);
  const slots = mode === 'circular' ? tracks.circularTrackSlots : tracks.linearTrackSlots;
  if (!Array.isArray(slots)) return;
  slots.forEach((slot, index) => {
    if (typeof slot === 'string') return;
    const path = `diagramOptions.tracks.${mode}TrackSlots[${index}]`;
    const scalarFields = mode === 'circular' ? ['radius', 'width'] : ['height', 'spacing'];
    coverObject(coverage, slot, path, [
      'kind', 'id', 'renderer', 'enabled', 'side', ...scalarFields,
      ...(mode === 'circular' ? ['innerGapPx', 'outerGapPx'] : []),
      'z', 'params'
    ]);
    // The slot is read by field name; each value is checked as it is covered.
    scalarFields.forEach((field) => coverTrackScalar(coverage, /** @type {Record<string, unknown>} */ (slot)[field], `${path}.${field}`));
    const params = slot.params;
    if (!isPlainObject(params)) return;
    coverObject(coverage, params, `${path}.params`, TRACK_PARAM_KEY_NAMES,
      unprojectedUnreadTrackParamKeys(mode, String(slot.renderer), params));
  });
};

/**
 * The similarity ring files: one BLAST table per ring and the files of each ring's comparison genome.
 * @param {RecipeCoverage} coverage
 * @param {CanonicalRenderRequest['diagramOptions']} options
 */
const coverConservationFiles = (coverage, options) => {
  (Array.isArray(options.conservationBlastFiles) ? options.conservationBlastFiles : []).forEach((ref, index) => (
    coverResourceRef(coverage, ref, `diagramOptions.conservationBlastFiles[${index}]`)));
  // The files of each ring's comparison genome (request schema 10).
  (Array.isArray(options.conservationFastaFiles) ? options.conservationFastaFiles : []).forEach((ring, index) => (
    (Array.isArray(ring) ? ring : []).forEach((ref, fileIndex) => (
      coverResourceRef(coverage, ref, `diagramOptions.conservationFastaFiles[${index}][${fileIndex}]`)))));
};

/**
 * @typedef {{ queryRecordIndex: number, subjectRecordIndex: number }} UnitPair A compared pair by drawn unit.
 * @typedef {object} ProteinSearchProjection The LOSATP search the recipe runs.
 * @property {Exclude<CanonicalGeneratedProteinComparison['mode'], 'none'>} mode
 * @property {UnitPair[]} pairs The pairs it compares; none for the records of adjacent rows.
 * @property {CanonicalGeneratedProteinComparison['settings']} settings
 * @typedef {'table' | 'search' | 'unread'} ComparisonRole What the recipe makes of a comparison: a BLAST table it
 *   gives, the search it runs, or what draws nothing (a marker of no search) or the search computes (its results).
 * @typedef {object} ComparisonProjection The one reading of a Linear request's comparisons that the recipe's coverage
 *   check and its options both take.
 * @property {CanonicalNucleotideBlastComparison[]} tables
 * @property {ProteinSearchProjection | null} search
 * @property {ComparisonRole[]} roles Each comparison's, in request order.
 */

/**
 * What the CLI runs and reads of a Linear request's comparisons (OV-3590). A protein search is its marker
 * (`generatedProteinComparison`): of a mode other than none, it is that search; of mode none, beside the results a
 * render stored, it is the search of the mode those results are (`storedProteinResultMode`), over the pairs of its
 * tables; of mode none alone it draws nothing. Results without a marker have no search to compute them.
 * @param {readonly CanonicalComparison[]} comparisons
 * @returns {ComparisonProjection}
 */
const projectComparisons = (comparisons) => {
  const markers = comparisons.filter((comparison) => comparison?.kind === 'generatedProteinComparison');
  const results = comparisons.filter(isResourceBackedCanonicalComparison);
  if (comparisons.some((comparison) => comparison?.kind !== 'nucleotideBlast' && comparison?.kind !== 'generatedProteinComparison'
    && !isResourceBackedCanonicalComparison(comparison))) {
    throw recipeUnavailable(msg('a comparison of an unknown kind has no current CLI projection.'));
  }
  if (markers.length > 1) throw recipeUnavailable(msg('more than one protein search has no current CLI projection.'));
  const marker = markers[0] ?? null;
  if (marker === null && results.length > 0) {
    throw recipeUnavailable(msg('a saved protein comparison result without its search has no current CLI projection.'));
  }
  const resultMode = storedProteinResultMode(results);
  if (results.length > 0 && marker?.mode === LOSATP_NO_SEARCH_MODE && (resultMode === ''
    || results.some((result) => result.kind === 'precomputedProteinComparison' && result.proteinMatches === false))) {
    throw recipeUnavailable(msg('a saved comparison table in protein form has no current CLI projection.'));
  }
  /** @type {ProteinSearchProjection | null} */
  let search = null;
  if (marker !== null && marker.mode !== LOSATP_NO_SEARCH_MODE) {
    search = { mode: marker.mode, pairs: marker.pairs, settings: marker.settings };
  } else if (marker !== null && resultMode !== '') {
    const pairs = resultMode === 'pairwise'
      ? results.flatMap((result) => (result.kind === 'precomputedProteinComparison'
        ? [{ queryRecordIndex: result.queryRecordIndex, subjectRecordIndex: result.subjectRecordIndex }] : []))
      : [];
    search = { mode: resultMode, pairs, settings: marker.settings };
  }
  return {
    tables: comparisons.filter((comparison) => comparison.kind === 'nucleotideBlast'),
    search,
    roles: comparisons.map((comparison) => {
      if (comparison.kind === 'nucleotideBlast') return 'table';
      return comparison.kind === 'generatedProteinComparison' && search !== null ? 'search' : 'unread';
    })
  };
};

/**
 * `--losat losatp`, its mode, and each setting that differs from what the CLI writes without its option.
 * @param {ProteinSearchProjection} search
 * @returns {string[]}
 */
const proteinSearchArgs = (search) => {
  const args = ['--losat', PROTEIN_COMPARISON_FLAGS.program, '--losatp_mode', PROTEIN_COMPARISON_FLAGS.modes[search.mode]];
  /** @type {Readonly<Record<string, unknown>>} */
  const settings = search.settings;
  PROTEIN_COMPARISON_FLAGS.settings.forEach(({ setting, parameter, flag, cliDefault }) => {
    const held = storedComparisonSetting(settings, setting);
    const value = parameter === null ? held : /** @type {Record<string, unknown>} */ (
      /** @type {{ parameters: Record<string, unknown> }} */ (held).parameters)[parameter];
    if (value === cliDefault) return;
    if (flag === null) {
      throw recipeUnavailable(msg('a protein comparison setting that has no CLI option differs from its default.'));
    }
    const words = /** @type {Readonly<Record<string, string>>} */ (PROTEIN_COMPARISON_FLAGS.words);
    args.push(flag, typeof value === 'boolean' || value === null ? words[String(value)] : String(value));
  });
  return args;
};

/**
 * The request's comparisons: a BLAST table's fields, and a protein search's settings, each key the CLI has an option
 * for (`PROTEIN_COMPARISON_FLAGS`); what the recipe does not read is metadata.
 * @param {RecipeCoverage} coverage
 * @param {readonly CanonicalComparison[]} comparisons
 */
const coverComparisons = (coverage, comparisons) => {
  const { roles } = projectComparisons(comparisons);
  const settingRows = PROTEIN_COMPARISON_FLAGS.settings;
  comparisons.forEach((comparison, index) => {
    const path = `comparisons[${index}]`;
    if (roles[index] === 'unread') {
      coverObject(coverage, comparison, path, [], Object.keys(comparison));
    } else if (comparison.kind === 'nucleotideBlast') {
      // `sourceName`, the name of the file the user gave (null for a LOSAT result), names the table in Run info and
      // draws nothing; the recipe's `-b` file is the resource, whose name a CLI run stores again.
      coverObject(coverage, comparison, path, [
        'kind', 'resourceId', 'queryRecordIndex', 'subjectRecordIndex'
      ], ['sourceName']);
    } else if (comparison.kind === 'generatedProteinComparison') {
      coverObject(coverage, comparison, path, ['kind', 'mode', 'pairs', 'settings']);
      /** @type {Record<string, unknown>} */
      const settings = comparison.settings;
      const keys = [...new Set(settingRows.map(({ setting }) => setting))];
      coverObject(coverage, settings, `${path}.settings`, keys);
      keys.forEach((setting) => {
        const parameters = settingRows.flatMap((row) => (row.setting === setting && row.parameter !== null ? [row.parameter] : []));
        const field = `${path}.settings.${setting}`;
        if (parameters.length === 0) {
          if (storedComparisonSetting(settings, setting) === undefined) throw recipeUnavailable(msg('semantic field "{field}" is malformed.'), { field });
          return;
        }
        coverObject(coverage, settings[setting], field, ['kind', 'parameters']);
        coverObject(coverage, /** @type {{ parameters: unknown }} */ (settings[setting]).parameters, `${field}.parameters`, parameters);
      });
    }
  });
};

/** @param {CanonicalRenderRequest} request */
const validateCurrentSemanticCoverage = (request) => {
  /** @type {RecipeCoverage} */
  const coverage = { schema: request.schema, consumedPaths: new Set(), metadataPaths: new Set() };
  coverObject(coverage, request, '', [
    'mode', 'grouping', 'records', 'diagramOptions', 'layout', 'comparisons', 'output'
  ], ['schema']);
  // A Circular batch of one record is what the CLI writes for `--gbk <file> -o <prefix>`: its one output is the
  // recipe's `-o` (OV-3191). A batch of several outputs names each record's file, which no one `-o` gives.
  const supportedGroupings = request.mode === 'circular' ? ['single', 'grid', 'batch'] : ['single'];
  if (!supportedGroupings.includes(request.grouping)) {
    throw recipeUnavailable(msg('batch or multiple-output semantics have no single current CLI projection.'));
  }
  if (Array.isArray(request.output) && request.output.length !== 1) {
    throw recipeUnavailable(msg('per-record batch output names have no single current CLI projection.'));
  }

  (Array.isArray(request.records) ? request.records : []).forEach((record, index) => {
    const path = `records[${index}]`;
    coverObject(coverage, record, path, [
      'cardinality', 'source', 'selector', 'windows', 'presentation', 'display'
    ], ['recordKey']);
    coverObject(coverage, record.display, `${path}.display`, ['isCircular', 'startCoordinate']);
    if (!['all', 'exactly_one'].includes(record.cardinality)) {
      throw recipeUnavailable(msg('record cardinality "{cardinality}" has no current CLI projection.'), { cardinality: String(record.cardinality || 'missing') });
    }
    coverObject(
      coverage,
      record.source,
      `${path}.source`,
      ['kind', ...recordSourceFilesOf(record.source?.kind).map(({ field }) => field)]
    );
    if (record.selector) {
      if (!['recordId', 'recordIndex'].includes(record.selector.kind)) {
        throw recipeUnavailable(msg('record selector "{selector}" has no current CLI projection.'), { selector: String(record.selector.kind || 'unknown') });
      }
      coverObject(
        coverage,
        record.selector,
        `${path}.selector`,
        record.selector.kind === 'recordIndex' ? ['kind', 'index'] : ['kind', 'value']
      );
    }
    // A record drawn in several windows is written as records-table rows that share a record_group value (D-32).
    record.windows.forEach((window, windowIndex) => {
      coverObject(coverage, window, `${path}.windows[${windowIndex}]`, ['start', 'end', 'reverseComplement', 'column']);
    });
    coverObject(coverage, record.presentation, `${path}.presentation`, [
      'label', 'subtitle', 'reverseComplement', 'gridRow', 'gridColumn'
    ]);
    /** @type {const} */ (['gridRow', 'gridColumn']).forEach((field) => {
      const value = /** @type {unknown} */ (record.presentation[field]); // read as text too: a blank cell is ''
      if (value !== null && value !== undefined && value !== '' && gridCoordinate(value) === '') {
        throw recipeUnavailable(msg('record placement "{field}" is invalid.'), { field: `${path}.presentation.${field}` });
      }
    });
  });

  const options = request.diagramOptions;
  coverObject(coverage, options, 'diagramOptions', new Set([
    ...DIAGRAM_OPTION_FIELDS,
    'featurePlacements',
    'featureOverrides'
  ]));
  (options.featureOverrides || []).forEach((row, index) => {
    coverObject(coverage, row, `diagramOptions.featureOverrides[${index}]`, [
      'recordKey', 'biologicalFeatureId', 'featureVisibility', 'labelVisibility', 'labelText'
    ]);
  });
  if ((options.annotations?.sets || []).some((set) => (set?.annotations || [])
    .some((item) => item?.target?.kind === 'featureIdentity'))) {
    throw recipeUnavailable(msg('annotations that name a source feature have no current CLI projection.'));
  }
  (options.featurePlacements || []).forEach((row, index) => {
    const path = `diagramOptions.featurePlacements[${index}]`;
    coverObject(coverage, row, path, ['recordKey', 'biologicalFeatureId', 'placement']);
    coverObject(coverage, row.placement, `${path}.placement`, row.placement?.kind === 'main' ? ['kind'] : ['kind', 'side', 'level']);
  });
  coverObject(coverage, options.configOverrides || {}, 'diagramOptions.configOverrides', Object.keys(
    options.configOverrides || {}
  ));
  coverTrackSlots(coverage, options.tracks || {}, request.mode);
  coverObject(coverage, options.output || {}, 'diagramOptions.output', ['legend', 'plotTitlePosition']);
  coverObject(coverage, options.colors || {}, 'diagramOptions.colors', [
    'colorTable', 'colorTableFile', 'defaultColors', 'defaultColorsPalette', 'defaultColorsFile'
  ]);
  /** @type {const} */ (['colorTable', 'colorTableFile', 'defaultColors', 'defaultColorsFile']).forEach((field) => (
    coverResourceRef(coverage, options.colors?.[field], `diagramOptions.colors.${field}`)
  ));
  coverObject(coverage, options.featureShapes || {}, 'diagramOptions.featureShapes', Object.keys(
    options.featureShapes || {}
  ));
  /** @type {const} */ ([
    'featureVisibilityTableFile', 'labelWhitelistFile', 'qualifierPriorityFile',
    'qualifierPriorityTable', 'labelOverrideFile'
  ]).forEach((field) => coverResourceRef(coverage, options[field], `diagramOptions.${field}`));
  (options.featureDensityTracks ?? []).forEach((track, index) => {
    const path = `diagramOptions.featureDensityTracks[${index}]`;
    coverObject(coverage, track, path, FEATURE_DENSITY_TRACK_WORDS.map(({ path: [field] }) => field));
    coverObject(coverage, track.query, `${path}.query`, FEATURE_DENSITY_TRACK_WORDS
      .filter(({ path: [field] }) => field === 'query').map(({ path: [, key] }) => key));
  });
  (Array.isArray(options.depthTracks) ? options.depthTracks : []).forEach((track, index) => {
    const path = `diagramOptions.depthTracks[${index}]`;
    coverObject(coverage, track, path, [
      'source', 'label', 'color', 'height', 'largeTickInterval', 'smallTickInterval',
      'tickFontSize', ...SERIES_SETTINGS.map(([, key]) => key)
    ]);
    const refs = Array.isArray(track.source) ? track.source : [track.source];
    refs.forEach((ref, refIndex) => coverResourceRef(
      coverage, ref, `${path}.source${Array.isArray(track.source) ? `[${refIndex}]` : ''}`
    ));
  });
  coverConservationFiles(coverage, options);
  if (options.annotations !== undefined) {
    throw recipeUnavailable(msg('canonical annotation semantics have no fully lossless current CLI projection.'));
  }

  const layoutFields = request.mode === 'linear'
    ? ['recordGapPx', 'multiRecordPositions', 'recordTranslations', 'similarityAlignment']
    : [
        'multiRecordSizeMode', 'multiRecordMinRadiusRatio', 'multiRecordColumnGapRatio',
        'multiRecordRowGapRatio', 'multiRecordPositions', 'recordLayout', 'oneCircleGapDegrees',
        'oneCircleMinLength', 'oneCircleRecordBand'
      ];
  coverObject(coverage, request.layout || {}, 'layout', layoutFields);
  if (request.mode === 'linear') {
    const translations = request.layout?.recordTranslations;
    if (translations != null) {
      if (!Array.isArray(translations) || (translations.length !== 0 && translations.length !== request.records.length) ||
          translations.some((item, index) => (
            !isPlainObject(item) || Object.keys(item).sort().join(',') !== 'recordKey,x,y' ||
            item.recordKey !== request.records[index].recordKey || item.x !== 0 || item.y !== 0
          ))) {
        throw recipeUnavailable(msg('nonzero or incomplete record position offsets have no current CLI projection.'));
      }
    }
    if (request.layout?.similarityAlignment != null) {
      throw recipeUnavailable(msg('a resolved similarity alignment has no current CLI projection.'));
    }
  }
  coverComparisons(coverage, Array.isArray(request.comparisons) ? request.comparisons : []);
  const [output, outputPath] = Array.isArray(request.output) ? [request.output[0], 'output[0]'] : [request.output, 'output'];
  coverObject(coverage, output, outputPath, ['prefix', 'formats', 'overwrite', 'interactiveMetadataPolicy']);
  if (output.interactiveMetadataPolicy !== 'auto') {
    throw recipeUnavailable(msg('the interactive metadata policy has no current CLI projection.'));
  }
  return {
    schema: coverage.schema,
    consumedPaths: Array.from(coverage.consumedPaths).sort(),
    metadataPaths: Array.from(coverage.metadataPaths).sort()
  };
};

/**
 * The CLI option of each resource kind of a record source file, which is also its records-table column, and the
 * extension of the file name a recipe gives a file without one. The one CLI projection of the input types: a
 * GenBank file is `--gbk`, a GFF3 file `--gff` with its FASTA `--fasta`, a FASTA alone `--fasta`.
 * @typedef {'gbk' | 'gff' | 'fasta'} CliSourceOption
 * @type {Readonly<Record<RecordSourceFileResource, Readonly<{ option: CliSourceOption, extension: string }>>>}
 */
const CLI_SOURCE_FILES = Object.freeze({
  genbank: Object.freeze({ option: 'gbk', extension: 'gbk' }),
  gff3: Object.freeze({ option: 'gff', extension: 'gff3' }),
  fasta: Object.freeze({ option: 'fasta', extension: 'fasta' })
});
/** @typedef {(typeof RECORD_SOURCE_FILES)[CanonicalRecord['source']['kind']][number]['resource']} RecordSourceFileResource */


/**
 * @param {CanonicalRecord | null | undefined} record
 * @returns {SourceSpec}
 */
const sourceSpec = (record) => {
  /** @type {Record<string, unknown>} */
  const source = isPlainObject(record?.source) ? record.source : {};
  const files = recordSourceFilesOf(source.kind);
  if (!files.length) {
    throw recipeUnavailable(msg('source kind "{kind}" has no CLI recipe.'), { kind: String(source.kind || 'unknown') });
  }
  const kind = /** @type {CanonicalRecord['source']['kind']} */ (source.kind);
  return {
    kind,
    ids: files.map(({ field }) => String(source[field] || '').trim()),
    options: files.map(({ resource }) => CLI_SOURCE_FILES[resource].option),
    extensions: files.map(({ resource }) => CLI_SOURCE_FILES[resource].extension),
    countFormat: inputSequenceSource(inputTypeOfSourceKind(kind)).format
  };
};

// The row of each record, and, when the order of the positions within a row is
// not the record order (CI-02: Up/Down), each record's 1-based place in its row:
// a records table orders a row by `column`, then by its record order. The
// renderer's reading of the tokens (`recordOrderPlaces`).
/**
 * @param {CanonicalRenderRequest} request
 * @param {readonly CanonicalRecord[]} records
 */
const layoutRows = (request, records) => {
  const positions = request.layout?.multiRecordPositions;
  /** @type {number[]} */
  const columns = [];
  if (positions == null) return { rows: [], columns };
  if (!Array.isArray(positions)) {
    throw recipeUnavailable(msg('record placement is invalid.'));
  }
  if (positions.length === 0) return { rows: [], columns };
  // Each record as the renderer names it (`recordOrderPlaces`, OV-3473): by `#N` or by the ID its selector names.
  const placement = recordOrderPlaces(positions, records.map((record) => (
    isPlainObject(record?.selector) && record.selector.kind === 'recordId' ? String(record.selector.value) : null)));
  if (placement.kind !== 'placed') {
    throw recipeUnavailable(placement.kind === 'refused' && placement.at === null
      ? msg('record placement is incomplete for a records table.')
      : msg('record placement cannot be projected into a records table.'));
  }
  return { rows: placement.rows, columns: placement.places ?? columns };
};

/**
 * The region string of a request window without its record (`gbdraw/io/regions.py` `region_text`, which reads it
 * back): a window whose start is after its end runs across the origin and says `:origin` (PD-OI-122); without it the
 * larger number first is the reversed span.
 * @param {{ start: number, end: number, reverseComplement: boolean }} window
 */
const regionText = ({ start, end, reverseComplement }) => (
  `${Number(start)}-${Number(end)}${Number(start) > Number(end) ? ':origin' : ''}${reverseComplement ? ':rc' : ''}`
);

/**
 * The `--region` arguments of a command line's records: each window under its record's name. A record without a
 * selector (the record of a file of one record, as the CLI writes it) is named by its place among the records the CLI
 * reads (`assign_region_specs` in `gbdraw/io/regions.py`), not among the request's records.
 * @param {readonly CanonicalRecord[]} records
 * @param {(index: number) => number | Promise<number>} readCount How many records the CLI reads of record `index`'s input.
 * @returns {Promise<string[]>}
 */
const regionArgs = async (records, readCount) => {
  const placed = records.map((record) => record.windows.length > 0 && !selectorText(record.selector));
  /** @type {string[]} */
  const args = [];
  let readBefore = 0;
  for (const [index, record] of records.entries()) {
    const selector = selectorText(record.selector) || `#${readBefore + 1}`;
    record.windows.forEach((window) => args.push(...optionTokens('--region', [`${selector}:${regionText(window)}`])));
    if (placed.slice(index + 1).some(Boolean)) readBefore += await readCount(index);
  }
  return args;
};

/**
 * @param {unknown} value
 * @returns {number | ''}
 */
const gridCoordinate = (value) => {
  if (value === null || value === undefined || value === '') return '';
  const numeric = Number(value);
  return Number.isInteger(numeric) && numeric > 0 ? numeric : '';
};

/**
 * The Worker helper `planRecordPlaces`: the columns Python's drawing gives each request record
 * (gbdraw/web_support/linear_units.py `plan_record_places`).
 * @typedef {(payload: { records: RecordPlaceInput[] }) => Promise<{ result?: unknown }>} RecordPlacePlanner
 */
/**
 * The columns of the records a placed Linear file drawn whole draws, and of every other record, as Python numbers
 * them (OV-3072): such a file takes a column per record, and the later columns of its row move after them. The
 * records table writes each drawn record as a row of its own, so it reads these columns rather than the request's.
 * @param {readonly CanonicalRecord[]} records
 * @param {readonly number[]} drawnRecords How many records each request record draws.
 * @param {RecordPlacePlanner | null} planRecordPlaces
 * @returns {Promise<RecordPlace[]>}
 */
const plannedRecordPlaces = async (records, drawnRecords, planRecordPlaces) => {
  const unavailable = () => recipeUnavailable(msg('this record cardinality cannot be preserved by a CLI records table.'));
  if (!planRecordPlaces) throw unavailable();
  const { result } = await planRecordPlaces({
    records: records.map((record, index) => ({
      gridRow: record.presentation.gridRow ?? null,
      gridColumn: record.presentation.gridColumn ?? null,
      windowColumns: record.windows.map((window) => window.column ?? null),
      drawnRecords: drawnRecords[index]
    }))
  });
  const places = Array.isArray(result) ? result : null;
  if (!places || places.length !== records.length || !places.every((place, index) => (
    isPlainObject(place) && Array.isArray(place.columns)
    && place.columns.length === (records[index].windows.length > 1 ? records[index].windows.length : drawnRecords[index])
  ))) throw unavailable();
  return /** @type {RecordPlace[]} */ (places);
};

/**
 * Writes `--records_table`: a row per record, a row per window of a record drawn in several (sharing a record_group,
 * PD-OI-122), and a row per record of a placed Linear file drawn whole (`#1`..`#n`), every record at the columns
 * Python's drawing gives it when such a file splits (`plannedRecordPlaces`).
 * @param {string[]} args
 * @param {readonly CanonicalRecord[]} records
 * @param {RecipeFiles} files
 * @param {{ options: readonly CliSourceOption[], sourcePaths: string[][], requestedRows: readonly (number | '')[],
 *   requestedColumns: readonly number[], drawnRecords: readonly number[], cliPositions: CliPositions,
 *   planRecordPlaces: RecordPlacePlanner | null }} table
 */
const appendRecordsTable = async (args, records, files, {
  options, sourcePaths, requestedRows, requestedColumns, drawnRecords, cliPositions, planRecordPlaces
}) => {
  const places = drawnRecords.some((count) => count > 1)
    ? await plannedRecordPlaces(records, drawnRecords, planRecordPlaces)
    : null;
  // The windows of a record drawn in several are table rows that share a record_group value (PD-OI-122).
  const grouped = records.some((record) => record.windows.length > 1);
  const columns = [
    ...options, 'record_label', 'record_subtitle', 'record_id', 'region', 'reverse_complement', 'order', 'row', 'column',
    'topology', 'display_start', ...(grouped ? ['record_group'] : [])
  ];
  const rows = records.flatMap((record, index) => {
    const selector = selectorText(record.selector);
    // Python's columns of the records or windows this record draws, when a file drawn whole takes several.
    const placedColumns = places?.[index].columns ?? [];
    const row = {
      ...Object.fromEntries(options.map((option, part) => [option, files.visibleName(sourcePaths[index][part])])),
      record_label: String(record.presentation?.label || ''),
      record_subtitle: String(record.presentation?.subtitle || ''),
      record_id: selector,
      region: '',
      reverse_complement: record.windows.length ? '0' : (record.presentation?.reverseComplement ? '1' : '0'),
      order: cliPositions[index][0],
      row: gridCoordinate(record.presentation?.gridRow) || requestedRows[index] || '',
      column: gridCoordinate(placedColumns[0]) || gridCoordinate(record.presentation?.gridColumn) || requestedColumns[index] || '',
      topology: record.display?.isCircular == null ? '' : record.display.isCircular ? 'circular' : 'linear',
      display_start: record.display?.startCoordinate ?? '',
      ...(grouped ? { record_group: '' } : {})
    };
    if (drawnRecords[index] > 1) {
      return cliPositions[index].map((order, at) => ({
        ...row, record_id: `#${at + 1}`, order, column: gridCoordinate(placedColumns[at]) || row.column
      }));
    }
    if (record.windows.length <= 1) {
      return [{ ...row, region: record.windows.length ? regionText(record.windows[0]) : '' }];
    }
    return record.windows.map((window, at) => ({
      ...row,
      region: regionText(window),
      column: gridCoordinate(placedColumns[at]) || gridCoordinate(window.column) || row.column,
      record_group: String(index + 1)
    }));
  });
  const tablePath = files.generatedTextPath(
    'records.tsv',
    tsv(columns, rows),
    'generatedFiles.source_recipe.records_table'
  );
  args.push('--records_table', tablePath);
};

/**
 * @param {string[]} args
 * @param {CanonicalRenderRequest} request
 * @param {RecipeFiles} files
 * @param {RecordPlacePlanner | null} planRecordPlaces
 * @returns {Promise<{ recordsTableUsed: boolean, cliPositions: CliPositions }>} Whether a records table carries the
 *   records, and the CLI position of each record it draws.
 */
const appendInputArgs = async (args, request, files, planRecordPlaces) => {
  const records = Array.isArray(request.records) ? request.records : [];
  if (records.length === 0) {
    throw recipeUnavailable(msg('the committed render has no source records.'));
  }
  const specs = records.map(sourceSpec);
  if (new Set(specs.map((spec) => spec.kind)).size !== 1) {
    throw recipeUnavailable(msg('the committed render mixes source kinds that the CLI cannot combine.'));
  }
  const { options, countFormat } = specs[0];
  const sourcePaths = specs.map((spec, recordIndex) => spec.ids.map((resourceId, partIndex) => (
    files.resourcePath(resourceId, {
      source: true,
      fallback: `record-${recordIndex + 1}.${spec.extensions[partIndex]}`
    })
  )));
  const sourceKeys = sourcePaths.map((paths) => paths.join('\0'));
  const hasDuplicateSources = new Set(sourceKeys).size !== sourceKeys.length;
  const recordNeedsTable = records.some((record) => (
    record.windows.length > 1
    || (record.display?.isCircular != null || record.display?.startCoordinate != null)
    || gridCoordinate(record.presentation?.gridColumn) !== ''
    || (request.mode === 'circular' && (
      record.windows.length > 0
      || Boolean(record.presentation?.label)
      || Boolean(record.presentation?.subtitle)
      || Boolean(record.presentation?.reverseComplement)
      || gridCoordinate(record.presentation?.gridRow) !== ''
    ))
  ));
  let circularSelectorNeedsTable = false;
  if (request.mode === 'circular') {
    for (const [index, record] of records.entries()) {
      if (
        record.selector
        && await files.resourceRecordCount(specs[index].ids.at(-1), countFormat) !== 1
      ) {
        circularSelectorNeedsTable = true;
        break;
      }
    }
  }
  const { rows: requestedRows, columns: requestedColumns } = layoutRows(request, records);
  records.forEach((record, index) => {
    const presentationRow = gridCoordinate(record.presentation?.gridRow);
    if (presentationRow !== '' && requestedRows.length && presentationRow !== requestedRows[index]) {
      throw recipeUnavailable(msg('record row placement conflicts with the layout.'));
    }
  });
  const recordsTableRequired = hasDuplicateSources || circularSelectorNeedsTable || recordNeedsTable;
  // How many records each request record draws, as table rows: a Linear file drawn whole at a place draws each of its
  // records in a column of its own (OV-3072); a table row names one record.
  const drawnRecords = records.map(() => 1);
  if (recordsTableRequired) {
    for (const [index, record] of records.entries()) {
      if (record.cardinality === 'exactly_one') continue;
      const count = await files.resourceRecordCount(specs[index].ids.at(-1), countFormat);
      if (count === 1) continue;
      if (
        request.mode === 'linear' && record.cardinality === 'all' && !record.selector && record.windows.length === 0
        && gridCoordinate(record.presentation?.gridColumn) !== '' && Number.isSafeInteger(count) && count > 1
      ) {
        drawnRecords[index] = count;
        continue;
      }
      throw recipeUnavailable(msg('this record cardinality cannot be preserved by a CLI records table.'));
    }
  }
  /** @type {number[][]} */
  const cliPositions = [];
  drawnRecords.reduce((next, count) => {
    cliPositions.push(Array.from({ length: count }, (_unused, at) => next + at));
    return next + count;
  }, 1);

  const loadComparison = request.mode === 'linear'
    && Array.isArray(request.comparisons)
    && request.comparisons.length > 0;
  const effectiveCardinality = request.mode === 'circular'
    ? 'all'
    // gbdraw/linear.py `_linear_cli_record_cardinality`: compared `--gff` input, or several inputs, read each file's first record.
    : ((options.includes('gff') || records.length > 1) && loadComparison ? 'first' : 'all');
  if (!recordsTableRequired) {
    for (const [index, record] of records.entries()) {
      const canonicalCardinality = String(record.cardinality || '');
      const cliCardinality = record.selector
        ? 'exactly_one'
        : effectiveCardinality;
      if (
        canonicalCardinality !== cliCardinality
        && await files.resourceRecordCount(specs[index].ids.at(-1), countFormat) !== 1
      ) {
        throw recipeUnavailable(msg('record cardinality "{cardinality}" cannot be preserved by the current CLI.'), { cardinality: canonicalCardinality || 'missing' });
      }
    }
  }

  if (recordsTableRequired) {
    await appendRecordsTable(args, records, files, {
      options, sourcePaths, requestedRows, requestedColumns, drawnRecords, cliPositions, planRecordPlaces
    });
    return { recordsTableUsed: true, cliPositions };
  }

  options.forEach((option, part) => args.push(`--${option}`, ...sourcePaths.map((paths) => paths[part])));

  if (request.mode !== 'linear') return { recordsTableUsed: false, cliPositions };
  // A record drawn in a window names its record in its `--region`.
  const selectors = records.map((record) => (record.windows.length ? '' : selectorText(record.selector)));
  if (selectors.some(Boolean)) args.push(...selectors.flatMap((value) => optionTokens('--record_id', [value])));
  const labels = records.map((record) => String(record.presentation?.label || ''));
  if (labels.some(Boolean)) args.push(...labels.flatMap((value) => optionTokens('--record_label', [value])));
  const subtitles = records.map((record) => String(record.presentation?.subtitle || ''));
  if (subtitles.some(Boolean)) args.push(...subtitles.flatMap((value) => optionTokens('--record_subtitle', [value])));
  const reverseFlags = records.map((record) => Boolean(record.presentation?.reverseComplement));
  if (reverseFlags.some(Boolean)) {
    args.push(...reverseFlags.flatMap((value) => ['--reverse_complement', value ? '1' : '0']));
  }
  args.push(...await regionArgs(records, (index) => (selectors[index] || effectiveCardinality === 'first'
    ? 1 : files.resourceRecordCount(specs[index].ids.at(-1), countFormat))));
  const rows = requestedRows.length
    ? requestedRows
    : records.map((record) => gridCoordinate(record.presentation?.gridRow));
  rows.forEach((row, index) => {
    if (row !== '') args.push('--multi_record_position', `#${index + 1}@${row}`);
  });
  return { recordsTableUsed: false, cliPositions };
};

/**
 * A value as its CLI token. A negative number JavaScript writes with an exponent (-1e-7) is written in plain
 * digits (-0.0000001): argparse reads a token that starts with "-" as an option unless it looks like a negative
 * number, and its pattern has no exponent. The digits are those of the shortest form, so the CLI reads the same number.
 * @param {unknown} value
 */
const cliToken = (value) => {
  const exponent = typeof value === 'number' ? /^-(\d)(?:\.(\d+))?e([+-]\d+)$/.exec(String(value)) : null;
  if (!exponent) return String(value);
  const [, lead, fraction = '', power] = exponent;
  const digits = `${lead}${fraction}`;
  const point = 1 + Number(power);
  if (point <= 0) return `-0.${'0'.repeat(-point)}${digits}`;
  return point >= digits.length ? `-${digits}${'0'.repeat(point - digits.length)}` : `-${digits.slice(0, point)}.${digits.slice(point)}`;
};

/**
 * An option and its values as CLI tokens: the one owner of how Run Info writes a value. argparse reads a token that
 * starts with "-" as an option unless it looks like a negative number, so a text that starts with "-" is written
 * `--option=value` when it is the option's only value; among several values of a list option argparse cannot read
 * it, and the Source recipe is unavailable. A number keeps `cliToken`'s rule.
 * @param {string} option
 * @param {readonly unknown[]} values
 * @returns {string[]}
 */
const optionTokens = (option, values) => {
  if (!values.some((value) => typeof value === 'string' && value.startsWith('-'))) return [option, ...values.map(cliToken)];
  if (values.length === 1) return [`${option}=${values[0]}`];
  throw recipeUnavailable(msg('{option} has several values and one of them starts with "-", which the CLI reads as an option.'), { option });
};

/**
 * @param {string[]} args
 * @param {string} option
 * @param {unknown} value
 */
const appendOption = (args, option, value) => {
  if (value === null || value === undefined || value === '') return;
  args.push(...optionTokens(option, [value]));
};

/**
 * @param {string[]} args
 * @param {unknown} value
 * @param {string} enabledOption
 * @param {string} [disabledOption]
 */
const appendBooleanOption = (args, value, enabledOption, disabledOption = '') => {
  if (value === true && enabledOption) args.push(enabledOption);
  else if (value === false && disabledOption) args.push(disabledOption);
};

const CONFIG_VALUE_OPTIONS = Object.freeze({
  'objects.features.arrow_geometry.head_length_ratio': '--arrow_head_length_ratio',
  'objects.features.arrow_geometry.shaft_width_ratio': '--arrow_shaft_width_ratio',
  'objects.features.block_stroke_color': '--block_stroke_color',
  'objects.features.line_stroke_color': '--line_stroke_color',
  'objects.text.font_family': '--font_family',
  // A requested figure size, as the request holds it ("180mm"); Auto has no leaf and writes no flag.
  'canvas.figure_width': '--figure_width',
  'canvas.figure_height': '--figure_height',
  'labels.rendering': '--label_rendering',
  // The GC content and GC skew value options, as the CLI parser spells them (gbdraw/cli_utils/common.py).
  ...GC_SERIES_FLAGS,
  'objects.depth.fill_color': '--depth_color',
  'objects.depth.axis_labels': '--depth_axis_labels',
  'objects.depth.min_depth': '--depth_min',
  'objects.depth.max_depth': '--depth_max',
  'objects.depth.large_tick_interval': '--depth_large_tick_interval',
  'objects.depth.small_tick_interval': '--depth_small_tick_interval',
  'objects.depth.tick_font_size': '--depth_tick_font_size'
});

const CIRCULAR_CONFIG_VALUE_OPTIONS = Object.freeze({
  'objects.axis.circular.stroke_color': '--axis_stroke_color',
  'objects.definition.circular.font_size': '--definition_font_size',
  'canvas.circular.track_type': '--track_type',
  'canvas.circular.track_narrowing_min_px': '--track_narrowing_min_px',
  'labels.spacing.circular': '--circular_label_spacing',
  'labels.circular.placement': '--label_placement',
  'labels.circular.line': '--label_line',
  'labels.circular.protection': '--label_protection',
  'objects.ticks.tick_labels.font_size': '--tick_label_font_size',
  'labels.unified_adjustment.outer_labels.x_radius_offset': '--outer_label_x_radius_offset',
  'labels.unified_adjustment.outer_labels.y_radius_offset': '--outer_label_y_radius_offset',
  'labels.unified_adjustment.inner_labels.x_radius_offset': '--inner_label_x_radius_offset',
  'labels.unified_adjustment.inner_labels.y_radius_offset': '--inner_label_y_radius_offset'
});

const LINEAR_CONFIG_VALUE_OPTIONS = Object.freeze({
  'objects.axis.linear.stroke_color': '--axis_stroke_color',
  'labels.spacing.linear': '--linear_label_spacing',
  'labels.linear.placement': '--label_placement',
  'labels.linear.rotation': '--label_rotation',
  'labels.linear.line': '--label_line',
  'labels.linear.protection': '--label_protection',
  'canvas.linear.track_layout': '--track_layout',
  'canvas.linear.track_axis_gap': '--track_axis_gap',
  'canvas.linear.comparison_height': '--comparison_height',
  'canvas.linear.default_gc_height': '--gc_height',
  'canvas.linear.depth_height': '--depth_height',
  'objects.scale.style': '--scale_style',
  'objects.scale.stroke_color': '--scale_stroke_color',
  'objects.scale.label_color': '--ruler_label_color',
  'objects.scale.stroke_width': '--scale_stroke_width',
  'objects.blast_match.style': '--pairwise_match_style'
});

const SHARED_LENGTH_OPTIONS = Object.freeze({
  'objects.features.block_stroke_width': '--block_stroke_width',
  'objects.features.line_stroke_width': '--line_stroke_width',
  'objects.legends.color_rect_size': '--legend_box_size',
  'objects.legends.font_size': '--legend_font_size'
});

const CIRCULAR_LENGTH_OPTIONS = Object.freeze({
  'objects.axis.circular.stroke_width': '--axis_stroke_width',
  'labels.font_size': '--label_font_size'
});

const LINEAR_LENGTH_OPTIONS = Object.freeze({
  'objects.axis.linear.stroke_width': '--axis_stroke_width',
  'objects.definition.linear.font_size': '--definition_font_size',
  'canvas.linear.default_cds_height': '--feature_height',
  'objects.scale.font_size': '--scale_font_size',
  'objects.scale.ruler_label_font_size': '--ruler_label_font_size',
  'labels.font_size.linear': '--label_font_size'
});

// A `--legend_rows` cell as `read_legend_rows_table` (gbdraw/cli_utils/common.py) reads it back: the reader splits
// lines and cells on CR, LF, and tab and keeps a quote, trims a key as JavaScript trims it, and reads a name that is
// blank as no rename; a control character (U+0000-U+001F, U+0085) is refused, as Python may strip it.
/** @param {unknown} value @param {boolean} key */
const legendRowsCell = (value, key) => (
  typeof value === 'string' && value.trim() !== '' && !/[\u0000-\u001f\u0085]/u.test(value) && (!key || value === value.trim())
);

/**
 * The `--legend_rows` table of a request's Legend row edit leaves (null without any), one line per key: the keys of
 * the edited order with their positions, then the other renamed and hidden keys in the leaves' order. The reader
 * gives back the names and the hidden keys in line order and the order by position, so a leaf the lines cannot give
 * back as it is makes the recipe unavailable (R12).
 * @param {{ names: unknown, hidden: unknown, order: unknown }} leaves
 * @returns {string | null}
 */
const legendRowsTable = ({ names = [], hidden = [], order = [] }) => {
  const lost = () => recipeUnavailable(msg('the Legend row edits cannot be written as a --legend_rows table.'));
  const pairs = Array.isArray(names) ? names : null;
  if (!pairs || !Array.isArray(hidden) || !Array.isArray(order)) throw lost();
  if (!pairs.every((pair) => Array.isArray(pair) && pair.length === 2 && legendRowsCell(pair[0], true) && legendRowsCell(pair[1], false))
    || ![...hidden, ...order].every((key) => legendRowsCell(key, true))) throw lost();
  const nameOf = new Map(pairs.map(([key, name]) => [/** @type {string} */ (key), /** @type {string} */ (name)]));
  const hiddenKeys = new Set(/** @type {string[]} */ (hidden));
  if (nameOf.size !== pairs.length || hiddenKeys.size !== hidden.length || new Set(order).size !== order.length) throw lost();
  const keys = [...new Set([...order, ...nameOf.keys(), ...hiddenKeys])].map(String);
  if (keys.length === 0) return null;
  // `position` is on every shown line or on none (OV-2514).
  if (order.length && keys.some((key) => !order.includes(key) && !hiddenKeys.has(key))) throw lost();
  const lines = keys.map((key) => [key, nameOf.get(key) ?? '', hiddenKeys.has(key) ? 'true' : '', order.includes(key) ? String(order.indexOf(key) + 1) : '']);
  const readBack = (/** @type {number} */ column) => lines.filter((line) => line[column]).map((line) => line[0]);
  if (readBack(1).join('\t') !== [...nameOf.keys()].join('\t') || readBack(2).join('\t') !== [...hiddenKeys].join('\t')) throw lost();
  return `${[['key', 'name', 'hidden', 'position'], ...lines].map((line) => line.join('\t')).join('\n')}\n`;
};

// `--canvas_padding TOP,RIGHT,BOTTOM,LEFT` of the `canvas.padding` leaf (four px, each finite and 0 or more); all
// zeros is no padding, which the CLI writes as no flag.
/** @param {unknown} value @returns {string | null} */
const canvasPaddingArg = (value) => {
  if (value === undefined) return null;
  if (!Array.isArray(value) || value.length !== 4
    || !value.every((side) => typeof side === 'number' && Number.isFinite(side) && side >= 0)) {
    throw recipeUnavailable(msg('the canvas padding is not four {unit} numbers of 0 or more.'), { unit: SVG_SIZE_UNIT });
  }
  return value.some((side) => side !== 0) ? value.map(String).join(',') : null;
};

/**
 * @param {string[]} args
 * @param {CanonicalRenderRequest} request
 * @param {RecipeFiles} files
 * @param {CliLegendRowMoves} legendRowMoves The rule rows the recipe's color table renames (`cliSpecificColorTable`).
 */
const appendConfigOverrides = (args, request, files, legendRowMoves) => {
  const options = request.diagramOptions || {};
  const overrides = isPlainObject(options.configOverrides) ? options.configOverrides : {};
  const consumed = new Set();
  /** @param {string} path */
  const take = (path) => {
    if (!Object.hasOwn(overrides, path)) return undefined;
    consumed.add(path);
    return overrides[path];
  };

  Object.entries({
    ...CONFIG_VALUE_OPTIONS,
    ...(request.mode === 'linear' ? LINEAR_CONFIG_VALUE_OPTIONS : CIRCULAR_CONFIG_VALUE_OPTIONS)
  }).forEach(([path, option]) => appendOption(args, option, take(path)));
  // Wrap Rows: `auto` or a length in bp, as the form holds them; null and "none" are off, which the CLI writes as no
  // flag. Other stored text (a Python API Session's "5kb") is not written as typed: the CLI may not read it back (R12).
  if (request.mode === 'linear') {
    const wrap = wrapFormValue(take(LINEAR_WRAP_LENGTH_PATH));
    if (wrap.lost) throw recipeUnavailable(msg('the wrap length is not a value the CLI reads back.'));
    appendOption(args, '--wrap_length', wrap.value);
  }
  // D-04: a request reads a scale interval of 0 or less as automatic, which the CLI writes as no flag.
  const scaleInterval = take('objects.scale.interval');
  appendOption(args, '--scale_interval', typeof scaleInterval === 'number' && scaleInterval <= 0 ? null : scaleInterval);

  appendBooleanOption(args, take('canvas.show_gc'), '--gc', '--no-gc');
  appendBooleanOption(args, take('canvas.show_skew'), '--skew', '--no-skew');
  take('canvas.show_depth');
  appendBooleanOption(args, take('canvas.strandedness'), '--separate_strands');
  appendBooleanOption(args, take('canvas.resolve_overlaps'), '--resolve_overlaps');
  appendOption(args, '--feature_overlap_tolerance_bp', take('canvas.feature_overlap_tolerance_bp'));
  appendBooleanOption(
    args, take('objects.gc_content.show_axis'),
    '--show_gc_content_axis', '--hide_gc_content_axis'
  );
  appendBooleanOption(
    args, take('objects.gc_content.show_ticks'),
    '--show_gc_content_ticks', '--hide_gc_content_ticks'
  );
  appendBooleanOption(args, take('objects.depth.normalize'), '--depth_log_scale', '--no_depth_log_scale');
  appendBooleanOption(args, take('objects.depth.show_axis'), '--show_depth_axis', '--hide_depth_axis');
  appendBooleanOption(args, take('objects.depth.show_ticks'), '--show_depth_ticks', '--hide_depth_ticks');
  appendBooleanOption(args, take('objects.depth.share_axis'), '--share_depth_axis');
  appendBooleanOption(args, take('objects.scale.show'), '', '--hide_scale');
  appendOption(args, '--canvas_padding', canvasPaddingArg(take(LEGEND_EDIT_CONFIG_PATHS.canvasPadding)));
  const legendRows = legendRowsTable(cliLegendRowLeaves(take, legendRowMoves));
  if (legendRows) {
    args.push('--legend_rows', files.generatedTextPath('legend-rows.tsv', legendRows, 'generatedFiles.source_recipe.legend_rows'));
  }

  const blacklist = take('labels.filtering.blacklist_keywords');
  if (Array.isArray(blacklist) && blacklist.length > 0) {
    appendOption(args, '--label_blacklist', blacklist.join(','));
  } else if (blacklist !== undefined && !Array.isArray(blacklist)) {
    throw recipeUnavailable(msg('the label blacklist is malformed.'));
  }

  const scopePath = request.mode === 'linear' ? 'labels.linear.scope' : 'labels.circular.scope';
  const scope = take(scopePath);
  if (scope !== undefined) {
    if (request.mode === 'linear') {
      appendOption(args, '--show_labels', scope);
    } else {
      const value = { outer: 'out', both: 'both', none: 'none' }[String(scope)];
      if (!value) throw recipeUnavailable(msg('unsupported label scope "{scope}".'), { scope: String(scope) });
      appendOption(args, '--labels', value);
    }
  }

  if (request.mode === 'linear') {
    // Without --ruler_label_font_size the CLI ruler labels follow
    // --scale_font_size; this render keeps the configured ruler-label sizes.
    /** @param {string} prefix */
    const hasSizedOverride = (prefix) => ['short', 'long'].some(
      (size) => Object.hasOwn(overrides, `${prefix}.${size}`)
    );
    const drawsRulerLabels = overrides['objects.scale.style'] === 'ruler'
      || overrides['canvas.linear.ruler_on_axis'] === true;
    if (
      drawsRulerLabels
      && hasSizedOverride('objects.scale.font_size')
      && !hasSizedOverride('objects.scale.ruler_label_font_size')
    ) {
      throw recipeUnavailable(msg('the CLI ruler labels follow --scale_font_size, while this render keeps the default ruler-label font sizes.'));
    }
    appendBooleanOption(args, take('objects.definition.linear.show_replicon'), '--show_replicon');
    appendBooleanOption(args, take('objects.definition.linear.show_accession'), '', '--hide_accession');
    appendBooleanOption(args, take('objects.definition.linear.show_length'), '', '--hide_length');
    appendBooleanOption(args, take('canvas.linear.align_center'), '--align_center');
    appendBooleanOption(args, take('canvas.linear.keep_definition_left_aligned'), '--keep_definition_left_aligned');
    appendBooleanOption(args, take('canvas.linear.ruler_on_axis'), '--ruler_on_axis');
    appendBooleanOption(args, take('canvas.linear.normalize_length'), '--normalize_length');
  }

  const lengthOptions = {
    ...SHARED_LENGTH_OPTIONS,
    ...(request.mode === 'linear' ? LINEAR_LENGTH_OPTIONS : CIRCULAR_LENGTH_OPTIONS)
  };
  Object.entries(lengthOptions).forEach(([prefix, option]) => {
    const shortValue = take(`${prefix}.short`);
    const longValue = take(`${prefix}.long`);
    if (shortValue === undefined && longValue === undefined) return;
    if (shortValue === undefined || longValue === undefined || Number(shortValue) !== Number(longValue)) {
      throw recipeUnavailable(msg('size-specific setting "{setting}" cannot be expressed by the current CLI.'), { setting: prefix });
    }
    appendOption(args, option, shortValue);
  });

  appendBooleanOption(args, take(`labels.${request.mode}.italic_gene_labels`), '--italic_gene_labels');
  const identityScale = take(identityScalePathForMode(request.mode));
  if (Array.isArray(identityScale)) args.push('--identity_scale', String(identityScale[0]), String(identityScale[1]));
  if (request.mode === 'circular') {
    appendBooleanOption(args, take('canvas.circular.track_narrowing'), '', '--no_track_narrowing');
    appendBooleanOption(args, take('objects.definition.circular.show'), '', '--hide_definition');
    appendOption(args, '--conservation_color_scheme', take('objects.conservation.color_scheme'));
    const definitionInterval = take('objects.definition.circular.interval');
    if (definitionInterval !== undefined) {
      const fontSize = overrides['objects.definition.circular.font_size'];
      if (fontSize === undefined || Number(definitionInterval) !== Math.trunc(Number(fontSize) + 2)) {
        throw recipeUnavailable(msg('the custom circular definition interval has no CLI option.'));
      }
    }
    const configuredTitleFontSize = take('objects.definition.circular.plot_title_font_size');
    if (
      configuredTitleFontSize !== undefined
      && Number(configuredTitleFontSize) !== Number(options.plotTitleFontSize)
    ) {
      throw recipeUnavailable(msg('conflicting plot-title font settings cannot be expressed by the current CLI.'));
    }
  } else {
    ['name', 'subtitle', 'replicon', 'accession', 'length'].forEach((kind) => {
      const prefix = `objects.definition.linear.line_styles.${kind}`;
      const fields = [
        ['font_size', 'size'],
        ['font_weight', 'weight'],
        ['fill', 'color']
      ];
      const values = fields
        .map(([field, key]) => [key, take(`${prefix}.${field}`)])
        .filter(([, value]) => value !== undefined);
      if (values.length > 0) {
        appendOption(
          args,
          '--definition_line_style',
          `${kind}:${values.map(([key, value]) => `${key}=${value}`).join(',')}`
        );
      }
    });
  }

  const unsupported = Object.keys(overrides).filter((path) => !consumed.has(path));
  if (unsupported.length > 0) {
    throw recipeUnavailable(msg('setting "{setting}" has no current CLI projection.'), { setting: unsupported[0] });
  }
};

/** @param {{ resourceId?: unknown } | null | undefined} value */
const referencedResourceId = (value) => String(value?.resourceId || '').trim();

/**
 * @param {string[]} args
 * @param {CanonicalRenderRequest['diagramOptions']} options
 * @param {RecipeFiles} files
 * @param {string | null | undefined} colorTablePath The `-t` path of the recipe's own specific color table
 *   (`cliSpecificColorTable`), null when that table has no row, or undefined to name the request's table.
 */
const appendResourceOptions = (args, options, files, colorTablePath) => {
  /** @type {Partial<CanonicalColorOptions>} */
  const colors = isPlainObject(options.colors) ? options.colors : {};
  appendOption(args, '-p', colors.defaultColorsPalette);
  appendOption(args, '-t', colorTablePath);
  /** @type {[string, { resourceId?: unknown } | null | undefined, string][]} */
  const resourceOptions = [
    ['-t', colorTablePath === undefined ? colors.colorTable || colors.colorTableFile : null, 'specific-colors.tsv'],
    ['-d', colors.defaultColors || colors.defaultColorsFile, 'default-colors.tsv'],
    ['--feature_visibility_table', options.featureVisibilityTableFile, 'feature-visibility.tsv'],
    ['--label_whitelist', options.labelWhitelistFile, 'label-whitelist.tsv'],
    ['--qualifier_priority', options.qualifierPriorityFile || options.qualifierPriorityTable, 'qualifier-priority.tsv'],
    ['--label_table', options.labelOverrideFile, 'label-overrides.tsv']
  ];
  resourceOptions.forEach(([option, ref, fallback]) => {
    const resourceId = referencedResourceId(ref);
    if (resourceId) appendOption(args, option, files.resourcePath(resourceId, { fallback }));
  });
  if (Array.isArray(options.annotations?.sets) && options.annotations.sets.length > 0) {
    appendOption(
      args,
      '--annotation_table',
      files.generatedTextPath(
        'annotations.tsv',
        encodeAnnotationTable(options.annotations.sets),
        'generatedFiles.source_recipe.annotation_table'
      )
    );
  }
};

/**
 * @param {string[]} args
 * @param {CanonicalRenderRequest['diagramOptions'] & { mode: CanonicalRenderRequest['mode'] }} options
 * @param {RecipeFiles} files
 */
const appendDepthOptions = (args, options, files) => {
  const tracks = Array.isArray(options.depthTracks) ? options.depthTracks : [];
  tracks.forEach((track, trackIndex) => {
    const refs = Array.isArray(track?.source) ? track.source : [track?.source];
    const paths = refs.map((ref, recordIndex) => {
      const resourceId = referencedResourceId(ref);
      return resourceId
        ? files.resourcePath(resourceId, {
            // The file keeps its name's suffix, which the CLI reads its format from under auto, as the request does.
            ownName: true,
            fallback: `depth-${trackIndex + 1}-record-${recordIndex + 1}.tsv`
          })
        : '';
    });
    if (!paths.some(Boolean)) {
      throw recipeUnavailable(msg('depth track {n} has no source file.'), { n: trackIndex + 1 });
    }
    // Under auto the CLI reads a series' format from its files' names (D-36); a name no recipe file keeps could read
    // otherwise, and the recipe cannot tell how without Python's name rule.
    if ((track?.format ?? 'auto') === 'auto' && refs.some((ref) => referencedResourceId(ref) && !files.keepsReadName(referencedResourceId(ref)))) {
      throw recipeUnavailable(msg('depth track {n} reads its format from the name of a file that no recipe file can keep; choose the track\'s Format.'), { n: trackIndex + 1 });
    }
    args.push('--depth_track', ...paths);
  });
  /**
   * @param {string} option
   * @param {Exclude<keyof CanonicalLinearDepthTrack, 'source'>} field The depth track of each mode has these fields.
   */
  const appendTrackValues = (option, field) => {
    if (tracks.length === 0) return;
    args.push(...optionTokens(option, tracks.map((track) => {
      const value = track?.[field];
      return value === null || value === undefined || value === '' ? 'auto' : value;
    })));
  };
  appendTrackValues('--depth_track_label', 'label');
  appendTrackValues('--depth_track_color', 'color');
  if (options.mode === 'linear') appendTrackValues('--depth_track_height', 'height');
  appendTrackValues('--depth_track_large_tick_interval', 'largeTickInterval');
  appendTrackValues('--depth_track_small_tick_interval', 'smallTickInterval');
  appendTrackValues('--depth_track_tick_font_size', 'tickFontSize');
  // A series setting has its flag only when a series of the request sets it; each series then gives its value, and
  // a series without one the token the CLI reads as the default (`depth_track_inputs_from_cli`).
  SERIES_SETTINGS.forEach(([, key]) => {
    if (!tracks.some((track) => Object.hasOwn(track, key))) return;
    // Unset (null) is '', which the CLI reads as unset (a range bound then takes --depth_min/--depth_max, a negative
    // color the series color).
    args.push(...optionTokens(DEPTH_SERIES_FLAGS[key], tracks.map((track) => {
      const value = Object.hasOwn(track, key) ? track[key] : DEPTH_SERIES_DEFAULTS[key];
      return value === null ? '' : value;
    })));
  });
};

/**
 * @param {unknown} value
 * @param {{ allowFactor?: boolean }} [options]
 */
const formatCanonicalTrackScalar = (value, { allowFactor = false } = {}) => {
  if (!isPlainObject(value)) return value;
  const numeric = Number(value.value);
  const unit = String(value.unit || '').trim().toLowerCase();
  if (!Number.isFinite(numeric) || (unit !== 'px' && !(allowFactor && unit === 'factor'))) {
    throw recipeUnavailable(msg('a canonical track dimension cannot be represented by the current CLI.'));
  }
  return unit === 'px' ? `${numeric}px` : String(numeric);
};

// The params of an annotation slot, the same in both modes.
const ANNOTATION_TRACK_PARAM_KEYS = [
  'set_id', 'marks', 'lane_gap_px', 'padding_px', 'overflow', 'show_labels',
  'anchor_slot', 'to_slot', 'layer', 'cover_anchor', 'legend_label'
];
/** @type {Readonly<Record<'circular' | 'linear', Readonly<Record<string, Set<string>>>>>} */
const TRACK_PARAM_KEYS = Object.freeze({
  circular: {
    features: new Set(['lane_direction', 'legend_label']),
    ticks: new Set(['tick_label_layout', 'preset', 'legend_label']),
    dinucleotide_content: new Set(['nt', 'legend_label']),
    dinucleotide_skew: new Set(['nt', 'positive_color', 'negative_color', 'legend_label']),
    depth: new Set(['track_index', 'legend_label']),
    feature_density: new Set(['track', 'legend_label']),
    sequence_conservation: new Set(['track_index', 'source_index', 'legend_label']),
    annotations: new Set(ANNOTATION_TRACK_PARAM_KEYS),
    spacer: new Set(['legend_label'])
  },
  linear: {
    features: new Set(['legend_label']),
    dinucleotide_content: new Set(['nt', 'legend_label']),
    dinucleotide_skew: new Set(['nt', 'positive_color', 'negative_color', 'legend_label']),
    depth: new Set(['track_index', 'legend_label']),
    feature_density: new Set(['track', 'legend_label']),
    annotations: new Set(ANNOTATION_TRACK_PARAM_KEYS),
    spacer: new Set(['legend_label'])
  }
});

// Every params key a slot of either mode can carry into the recipe.
const TRACK_PARAM_KEY_NAMES = [...new Set(Object.values(TRACK_PARAM_KEYS)
  .flatMap((byRenderer) => Object.values(byRenderer).flatMap((keys) => [...keys])))];

// The params keys each renderer takes without reading them (gbdraw/tracks/circular.py and linear.py, generated): they
// do not change the drawing. The recipe leaves out those it does not project, such as the Web's bookkeeping on a
// comparison ring row (managed, series_key, label, color, fileName; OV-3009).
/** @type {Readonly<Record<'circular' | 'linear', Readonly<Record<string, readonly string[]>>>>} */
const UNREAD_TRACK_PARAM_KEYS = Object.freeze({
  circular: CIRCULAR_SLOT_UNREAD_PARAM_KEYS,
  linear: LINEAR_SLOT_UNREAD_PARAM_KEYS
});

/**
 * The keys of a slot's params that the recipe leaves out: its renderer does not read them, and the recipe does not
 * project them.
 * @param {CanonicalRenderRequest['mode']} mode
 * @param {string} renderer
 * @param {Record<string, unknown>} params
 * @returns {string[]}
 */
const unprojectedUnreadTrackParamKeys = (mode, renderer, params) => {
  const unread = new Set(Object.hasOwn(UNREAD_TRACK_PARAM_KEYS[mode], renderer)
    ? UNREAD_TRACK_PARAM_KEYS[mode][renderer]
    : []);
  const projected = TRACK_PARAM_KEYS[mode]?.[renderer];
  return Object.keys(params).filter((key) => unread.has(key) && !projected?.has(key));
};

/**
 * A slot's params as the recipe writes them: without the keys it leaves out (`unprojectedUnreadTrackParamKeys`).
 * @param {CanonicalRenderRequest['mode']} mode
 * @param {string} renderer
 * @param {unknown} params
 * @returns {unknown}
 */
const recipeTrackParams = (mode, renderer, params) => {
  if (!isPlainObject(params)) return params;
  const left = new Set(unprojectedUnreadTrackParamKeys(mode, renderer, params));
  return Object.fromEntries(Object.entries(params).filter(([key]) => !left.has(key)));
};

/**
 * @param {CanonicalRenderRequest['mode']} mode
 * @param {string} renderer
 * @param {unknown} params
 */
const validateTrackParams = (mode, renderer, params) => {
  if (!isPlainObject(params)) {
    throw recipeUnavailable(msg('a canonical track slot has malformed params.'));
  }
  const allowed = TRACK_PARAM_KEYS[mode]?.[renderer];
  if (!allowed) {
    throw recipeUnavailable(msg('track renderer "{renderer}" is not accepted by the current CLI.'), { renderer });
  }
  const unsupported = Object.keys(params).find((key) => !allowed.has(key));
  if (unsupported) {
    throw recipeUnavailable(msg('track field "{field}" cannot be projected losslessly.'), { field: `params.${unsupported}` });
  }
};

/**
 * The slot as the recipe writes it (`recipeTrackParams`), after its identity fields and params are checked.
 * @template {CanonicalCircularTrackSlot | CanonicalLinearTrackSlot} T
 * @param {T} slot
 * @param {CanonicalRenderRequest['mode']} mode
 * @returns {T}
 */
const validateStructuredTrackSlot = (slot, mode) => {
  if (!isPlainObject(slot)) {
    throw recipeUnavailable(msg('a canonical track slot is malformed.'));
  }
  if (slot.kind !== `${mode}TrackSlot`) {
    throw recipeUnavailable(msg('a canonical track slot has an invalid kind.'));
  }
  const id = typeof slot.id === 'string' ? slot.id.trim() : '';
  const renderer = typeof slot.renderer === 'string' ? slot.renderer.trim() : '';
  const allowedSides = mode === 'circular'
    ? new Set(['inside', 'outside', 'overlay'])
    : new Set(['above', 'below', 'overlay']);
  if (
    !id || !renderer || typeof slot.enabled !== 'boolean' || !Number.isInteger(slot.z)
    || (slot.side !== null && !allowedSides.has(slot.side))
  ) {
    throw recipeUnavailable(msg('a canonical track slot has invalid identity fields.'));
  }
  const recipeSlot = { ...slot, params: recipeTrackParams(mode, renderer, slot.params) };
  validateTrackParams(mode, renderer, recipeSlot.params);
  return recipeSlot;
};

// Read a slot token back with the CLI split rules (gbdraw/tracks/parsing.py:
// strip_inline_comment, one "@", one ":" in the head, "," between key=value
// options) and require the same identity and well-formed options. A token that
// the CLI would cut, re-split, or rename makes the recipe unavailable.
/**
 * @param {string} token
 * @param {{ id: string, renderer: string, exact?: boolean }} identity
 */
const assertCliSlotTokenLossless = (token, { id, renderer, exact = false }) => {
  const unavailable = () => recipeUnavailable(msg('a track slot contains text (",", ":", "@", or " #") that the CLI slot grammar cannot carry.'));
  const text = String(token).trim();
  const commentIndex = [' #', '\t#'].map((marker) => text.indexOf(marker)).find((index) => index >= 0);
  if (!text || text.startsWith('#') || commentIndex !== undefined) throw unavailable();
  const atIndex = text.indexOf('@');
  const head = atIndex < 0 ? text : text.slice(0, atIndex);
  const colonIndex = head.indexOf(':');
  if (colonIndex < 0) throw unavailable();
  const readId = head.slice(0, colonIndex).trim();
  const readRenderer = head.slice(colonIndex + 1).trim();
  const entries = (atIndex < 0 ? '' : text.slice(atIndex + 1)).split(',')
    .map((part) => part.trim()).filter(Boolean)
    .map((part) => {
      const equalsIndex = part.indexOf('=');
      if (equalsIndex < 0) throw unavailable();
      return [part.slice(0, equalsIndex).trim(), part.slice(equalsIndex + 1).trim()];
    });
  if (readId !== String(id).trim() || readRenderer !== String(renderer).trim()) throw unavailable();
  if (entries.some(([key, value]) => !key || !value)) {
    throw recipeUnavailable(msg('a canonical track slot has a malformed option.'));
  }
  const reread = `${readId}:${readRenderer}${entries.length
    ? `@${entries.map(([key, value]) => `${key}=${value}`).join(',')}`
    : ''}`;
  if (exact && reread !== text) throw unavailable();
};

/**
 * @param {string | CanonicalCircularTrackSlot | CanonicalLinearTrackSlot} slot
 * @param {CanonicalRenderRequest['mode']} mode
 * @param {CanonicalRenderRequest['diagramOptions']} options
 * @param {string | null} placedSide The side the slot's place beside the Axis index gives a Linear slot that names
 *   none (`placedLinearSides`); null without an Axis index.
 */
const trackSlotForRecipe = (slot, mode, options, placedSide) => {
  if (typeof slot === 'string') {
    const text = slot.trim();
    if (!text) {
      throw recipeUnavailable(msg('a canonical track slot cannot be empty.'));
    }
    try {
      const parsed = mode === 'circular'
        ? parseCircularTrackSlotSpec(text)
        : parseLinearTrackSlotSpec(text);
      assertCliSlotTokenLossless(text, parsed);
      validateTrackParams(mode, parsed.renderer, parsed.params || {});
    } catch (error) {
      if (error instanceof SourceRecipeUnavailable) throw error;
      throw recipeUnavailable(msg('a canonical track slot is not accepted by the current CLI.'));
    }
    return text;
  }

  const recipeSlot = validateStructuredTrackSlot(slot, mode);
  let token;
  try {
    if (mode === 'circular') {
      token = buildCircularTrackSlotSpec(
        // validateStructuredTrackSlot above required `slot.kind` to be `${mode}TrackSlot`.
        circularTrackSlotForRecipe(/** @type {CanonicalCircularTrackSlot} */ (recipeSlot)),
        options.dinucleotide,
        // The codec reads this key as the circular track type text.
        /** @type {string | undefined} */ (options.configOverrides?.['canvas.circular.track_type'])
      );
    } else {
      // A slot that names no dinucleotide states the request's, as Python read it (OV-490).
      const parsed = parseLinearTrackSlotSpec(recipeSlot, options.dinucleotide || 'GC');
      validateTrackParams('linear', parsed.renderer, parsed.params || {});
      const side = recipeSlot.side === null && placedSide !== null ? placedSide : parsed.side;
      token = buildLinearTrackSlotSpec(linearTrackSlotForRecipe({ ...parsed, side }), { includeEnabled: true });
    }
  } catch (error) {
    if (error instanceof SourceRecipeUnavailable) throw error;
    throw recipeUnavailable(msg('a canonical track slot cannot be projected losslessly.'));
  }
  assertCliSlotTokenLossless(token, { id: slot.id, renderer: slot.renderer, exact: true });
  return token;
};

/** @param {CanonicalCircularTrackSlot} slot */
const circularTrackSlotForRecipe = (slot) => ({
  ...slot,
  radius: formatCanonicalTrackScalar(slot?.radius, { allowFactor: true }),
  width: formatCanonicalTrackScalar(slot?.width, { allowFactor: true })
});

/** @param {LinearTrackSlot} slot */
const linearTrackSlotForRecipe = (slot) => ({
  ...slot,
  height: formatCanonicalTrackScalar(slot?.height),
  spacing: formatCanonicalTrackScalar(slot?.spacing)
});

/**
 * The sides Python reads for the slots of a Linear request with an Axis index: each slot that names no side takes the
 * side of its place, as the Web reads a stack with an index (`syncLinearSlotsFromAxisIndex`; OV-3157). Null without
 * an index, or when a slot cannot be read (its own token then says why).
 * @param {readonly unknown[]} slots
 * @param {unknown} axisIndex
 * @param {string} nt
 * @returns {(string | null)[] | null}
 */
const placedLinearSides = (slots, axisIndex, nt) => {
  if (!Number.isInteger(axisIndex)) return null;
  try {
    const placed = slots.map((slot) => parseLinearTrackSlotSpec(slot, nt));
    syncLinearSlotsFromAxisIndex(placed, /** @type {number} */ (axisIndex));
    return placed.map((slot) => slot?.side ?? null);
  } catch {
    return null;
  }
};

/**
 * The value at a word's path in a request track (`FEATURE_DENSITY_TRACK_WORDS`), or undefined.
 * @param {CanonicalFeatureDensityTrack} track
 * @param {readonly string[]} path
 * @returns {unknown}
 */
const featureDensityTrackValue = (track, path) => path.reduce(
  (/** @type {unknown} */ owner, key) => (isPlainObject(owner) ? owner[key] : undefined), track
);

/**
 * The text a word writes for a request track, or null when the word is not written: the field is unset, or holds the
 * value Python does not write (`unwritten`: `empty=draw`, the default, so a track reads as it did before `empty`).
 * @param {CanonicalFeatureDensityTrack} track
 * @param {{ path: readonly string[], unwritten: string | null }} word
 * @returns {string | null}
 */
const writtenFeatureDensityValue = (track, { path, unwritten }) => {
  const value = featureDensityTrackValue(track, path);
  return value === null || value === undefined || value === unwritten ? null : String(value);
};

// Read a track's words back with the CLI's rules (gbdraw/analysis/feature_density.py `parse_feature_density_words`:
// a word splits at its first "=", the key lowercased and given once, the value stripped, an empty value unset) and
// require each field to read as the track's own value. A value the words cannot carry makes the recipe unavailable.
/**
 * @param {readonly string[]} words
 * @param {CanonicalFeatureDensityTrack} track
 */
const assertFeatureDensityWordsLossless = (words, track) => {
  /** @type {Map<string, string>} */
  const read = new Map();
  const unavailable = () => recipeUnavailable(msg('a feature density track has a value the CLI words cannot carry.'));
  words.forEach((word) => {
    const at = word.indexOf('=');
    const key = word.slice(0, at).trim().toLowerCase();
    if (at < 0 || read.has(key)) throw unavailable();
    read.set(key, word.slice(at + 1).trim());
  });
  FEATURE_DENSITY_TRACK_WORDS.forEach((entry) => {
    if ((read.get(entry.word) ?? '') !== (writtenFeatureDensityValue(track, entry) ?? '')) throw unavailable();
  });
};

/**
 * The `--feature_density_track` words of a request track: `key=value` for each field it sets, in Python's order
 * (`FEATURE_DENSITY_TRACK_WORDS`, gbdraw/analysis/feature_density.py `feature_density_track_words`), read back
 * before they are written.
 * @param {CanonicalFeatureDensityTrack} track
 * @returns {string[]}
 */
const featureDensityTrackWords = (track) => {
  const words = FEATURE_DENSITY_TRACK_WORDS.flatMap((entry) => {
    const value = writtenFeatureDensityValue(track, entry);
    return value === null ? [] : [`${entry.word}=${value}`];
  });
  assertFeatureDensityWordsLossless(words, track);
  return words;
};

/**
 * @param {string[]} args
 * @param {CanonicalRenderRequest['diagramOptions']} options
 */
const appendFeatureDensityOptions = (args, options) => {
  (options.featureDensityTracks ?? []).forEach((track) => args.push('--feature_density_track', ...featureDensityTrackWords(track)));
};

/**
 * @param {string[]} args
 * @param {CanonicalRenderRequest} request
 */
const appendTrackOptions = (args, request) => {
  const options = request.diagramOptions || {};
  /** @type {Partial<CanonicalCircularTrackOptions> | Partial<CanonicalLinearTrackOptions>} */
  const tracks = isPlainObject(options.tracks) ? options.tracks : {};
  appendOption(args, '--center_reserved_radius', tracks.centerReservedRadius);
  const field = request.mode === 'circular' ? 'circularTrackSlots' : 'linearTrackSlots';
  const axisField = request.mode === 'circular' ? 'circularTrackAxisIndex' : 'linearTrackAxisIndex';
  const slots = tracks[field];
  if (slots === null || slots === undefined) {
    if (tracks[axisField] !== null && tracks[axisField] !== undefined) {
      throw recipeUnavailable(msg('track axis placement has no explicit track slots.'));
    }
    return;
  }
  if (!Array.isArray(slots)) {
    throw recipeUnavailable(msg('canonical track slots must be a list or have no value.'));
  }
  if (slots.length === 0) {
    throw recipeUnavailable(msg('an explicit empty track list means no tracks, which the current CLI cannot express.'));
  }
  const option = request.mode === 'circular' ? '--circular_track_slot' : '--linear_track_slot';
  // Python reads the lane or side of a slot that names none from its place beside the Axis index (OV-3157, OV-3186).
  const placedSides = request.mode === 'linear' ? placedLinearSides(slots, tracks[axisField], options.dinucleotide || 'GC') : null;
  /** @type {readonly (typeof slots)[number][]} */
  const rows = slots;
  const placedSlots = request.mode === 'circular' ? circularRequestSlotsWithPlacedLanes(rows, tracks[axisField]) : rows;
  placedSlots.forEach((slot, index) => appendOption(args, option, trackSlotForRecipe(slot, request.mode, options, placedSides?.[index] ?? null)));
  appendOption(
    args,
    request.mode === 'circular' ? '--circular_track_axis_index' : '--linear_track_axis_index',
    tracks[axisField]
  );
};

/**
 * The recipe files of the Circular comparison rings' BLAST tables. A ring without a label of its own is labeled by its
 * file's name (`default_conservation_label` in gbdraw/analysis/conservation.py): its file keeps the name Load reads it by, and a
 * name no recipe file can keep, which could give another label, makes the recipe unavailable.
 * @param {readonly ({ resourceId?: unknown } | null | undefined)[]} blasts
 * @param {readonly unknown[]} labels
 * @param {RecipeFiles} files
 */
const conservationBlastPaths = (blasts, labels, files) => blasts.map((ref, index) => {
  const resourceId = referencedResourceId(ref);
  const unlabeled = !String(labels[index] ?? '').trim();
  const path = files.resourcePath(resourceId, {
    ownName: unlabeled,
    keepName: unlabeled,
    fallback: `conservation-${index + 1}.tsv`,
    slot: `generatedFiles.source_recipe.conservation_blasts[${index}]`,
    nameHintSlot: `generatedFiles.circular_conservation_blasts[${index}]`
  });
  if (unlabeled && !files.keepsReadName(resourceId)) {
    throw recipeUnavailable(msg('comparison ring {n} is labeled by the name of a file that no recipe file can keep; give the ring a label.'), { n: index + 1 });
  }
  return path;
});

/**
 * @param {string[]} args
 * @param {CanonicalRenderRequest} request
 * @param {RecipeFiles} files
 * @param {LinearUnitRecords | null} units The request's drawn units (`SourceRecipeOptions.drawnUnits`).
 */
const appendComparisonOptions = (args, request, files, units) => {
  const options = request.diagramOptions || {};
  if (request.mode === 'circular') {
    const blasts = Array.isArray(options.conservationBlastFiles)
      ? options.conservationBlastFiles
      : [];
    if (blasts.length === 0) return;
    const genomes = (Array.isArray(options.conservationFastaFiles) ? options.conservationFastaFiles : [])
      .map((ring, index) => (Array.isArray(ring) ? ring : []).flatMap((ref, fileIndex) => {
        const resourceId = referencedResourceId(ref);
        const fallback = `comparison-${index + 1}${fileIndex > 0 ? `-${fileIndex + 1}` : ''}.fasta`;
        return resourceId ? [files.resourcePath(resourceId, { fallback })] : [];
      }));
    const labels = Array.isArray(options.conservationLabels) ? options.conservationLabels : [];
    const colors = Array.isArray(options.conservationColors) ? options.conservationColors : [];
    args.push('--conservation_blast', ...conservationBlastPaths(blasts, labels, files));
    // One file per ring keeps --conservation_sequence; a genome in several files needs
    // --conservation_genome, once per ring ('' alone for a ring without a genome).
    if (genomes.some((paths) => paths.length > 1)) {
      genomes.forEach((paths) => args.push('--conservation_genome', ...(paths.length > 0 ? paths : [''])));
    } else if (genomes.some((paths) => paths.length > 0)) {
      args.push('--conservation_sequence', ...genomes.map((paths) => paths[0] || ''));
    }
    if (labels.length > 0) args.push(...optionTokens('--conservation_labels', labels.map(String)));
    // A ring without a color of its own ('') is `auto` (gbdraw/circular.py conservation_colors_from_cli);
    // with no ring colored the flag is left out.
    if (colors.some((color) => String(color) !== '')) {
      args.push('--conservation_colors', ...colors.map((color) => String(color) || 'auto'));
    }
    appendOption(args, '--conservation_reference', options.conservationReference);
    appendOption(args, '--conservation_ring_width', options.conservationRingWidth);
    appendOption(args, '--conservation_ring_gap', options.conservationRingGap);
    return;
  }

  const { tables: comparisons, search } = projectComparisons(Array.isArray(request.comparisons) ? request.comparisons : []);
  if (comparisons.length === 0 && search === null) return;
  // A comparison names drawn units; the CLI's `#n` counts records (review S4).
  const unitRecords = unitRecordsOf(request.records, units);
  /** @param {unknown} unit */
  const recordOf = (unit) => (unitRecords && Number.isInteger(unit) ? unitRecords[Number(unit)] ?? null : null);
  /** @param {readonly UnitPair[]} pairs */
  const drawnPairs = (pairs) => pairs.map(({ queryRecordIndex, subjectRecordIndex }) => ({
    query: recordOf(queryRecordIndex), subject: recordOf(subjectRecordIndex)
  }));
  const drawable = drawnPairs(comparisons);
  const searched = drawnPairs(search?.pairs ?? []);
  if ([...drawable, ...searched].some(({ query, subject }) => !query || !subject)) {
    throw recipeUnavailable(msg('a comparison cannot be bound losslessly to its source records.'));
  }
  // The CLI refuses a comparison file for a record drawn in several windows (`refuse_file_comparison_of_windows`).
  if (drawable.some(({ query, subject }) => query?.oneOfSeveral || subject?.oneOfSeveral)) {
    throw recipeUnavailable(msg('the command line takes no comparison file for a record drawn in several windows.'));
  }
  // A `source=losat` row of a record drawn in windows searches every window pair of its records.
  if (searched.some(({ query, subject }) => query?.oneOfSeveral || subject?.oneOfSeveral)) {
    throw recipeUnavailable(msg('the command line lists no protein search pairs of a record drawn in several windows.'));
  }
  /** @param {typeof drawable} pairs */
  const recordPairs = (pairs) => pairs.map(({ query, subject }) => ({
    query: /** @type {LinearUnitRecord} */ (query).recordIndex, subject: /** @type {LinearUnitRecord} */ (subject).recordIndex
  }));
  const records = recordPairs(drawable);
  const losatRows = recordPairs(searched);
  if (search !== null) {
    // Only a Pairwise search lists its pairs, as `source=losat` rows of a comparisons table beside its BLAST table
    // rows (`source=table`); `-b` takes no LOSAT search (OV-3688).
    if (search.mode !== 'pairwise' && (losatRows.length > 0 || comparisons.length > 0)) {
      throw recipeUnavailable(msg('the command line lists no comparison table rows for this protein search mode.'));
    }
    // A search of every adjacent pair lists no pairs, and a comparisons table with BLAST rows needs them listed.
    if (losatRows.length === 0 && comparisons.length > 0) {
      throw recipeUnavailable(msg('the command line takes a BLAST table beside a protein search only when the search lists its pairs, and this search compares every adjacent pair.'));
    }
    args.push(...proteinSearchArgs(search));
    if (losatRows.length === 0) return;
  }
  const adjacent = losatRows.length === 0 && records.every(({ query, subject }, index) => query === index && subject === index + 1);
  if (adjacent) {
    const paths = comparisons.map((comparison, index) => files.resourcePath(
      referencedResourceId(comparison),
      {
        fallback: `comparison-${index + 1}.tsv`,
        slot: `generatedFiles.source_recipe.comparison_blasts[${index}]`,
        nameHintSlot: `generatedFiles.losat_blasts[${index}]`
      }
    ));
    if (paths.length > 0) args.push('-b', ...paths);
    return;
  }
  const rows = comparisons.map((comparison, index) => {
    const path = files.resourcePath(referencedResourceId(comparison), {
      fallback: `comparison-${index + 1}.tsv`,
      slot: `generatedFiles.source_recipe.comparison_blasts[${index}]`,
      nameHintSlot: `generatedFiles.losat_blasts[${index}]`
    });
    return { blastPath: path, query: `#${records[index].query + 1}`, subject: `#${records[index].subject + 1}` };
  });
  // The pairs the search compares are `source=losat` rows, without a file, after the BLAST tables' `source=table` rows.
  const searchRows = losatRows.map(({ query, subject }) => ({ query: `#${query + 1}`, subject: `#${subject + 1}`, source: 'losat' }));
  appendOption(
    args,
    '--comparisons_table',
    files.generatedTextPath(
      'comparisons.tsv',
      (finalNameForPath) => tsv(
        searchRows.length > 0 ? ['blast', 'query', 'subject', 'source'] : ['blast', 'query', 'subject'],
        [
          ...rows.map(({ blastPath, ...row }) => ({
            ...row, blast: finalNameForPath(blastPath), ...(searchRows.length > 0 ? { source: 'table' } : {})
          })),
          ...searchRows.map((row) => ({ ...row, blast: '' }))
        ]
      ),
      'generatedFiles.source_recipe.comparisons_table'
    )
  );
};

/**
 * @param {string[]} args
 * @param {CanonicalRenderRequest} request
 * @param {RecipeFiles} files
 * @param {string | null | undefined} colorTablePath See `appendResourceOptions`.
 * @param {LinearUnitRecords | null} units See `appendComparisonOptions`.
 */
const appendDiagramOptions = (args, request, files, colorTablePath, units) => {
  const options = request.diagramOptions || {};
  // `validateCurrentSemanticCoverage` admitted one output.
  const output = Array.isArray(request.output) ? request.output[0] : request.output;
  appendOption(args, '-o', output?.prefix);
  if (Array.isArray(output?.formats) && output.formats.length > 0) {
    appendOption(args, '-f', output.formats.join(','));
  }
  if (output?.overwrite === true) args.push('--overwrite');
  appendOption(args, '-l', options.output?.legend);
  if (request.mode === 'linear' || options.output?.plotTitlePosition !== 'none') {
    appendOption(args, '--plot_title_position', options.output?.plotTitlePosition);
  }
  if (options.selectedFeaturesSet !== null && options.selectedFeaturesSet !== undefined) {
    if (!Array.isArray(options.selectedFeaturesSet)) {
      throw recipeUnavailable(msg('selected features must be a list or have no value.'));
    }
    if (!options.selectedFeaturesSet.every((feature) => (
      typeof feature === 'string' && feature.trim().length > 0
    ))) {
      throw recipeUnavailable(msg('selected features must contain only non-empty strings.'));
    }
    if (options.selectedFeaturesSet.length > 0) {
      args.push(...optionTokens('-k', [options.selectedFeaturesSet.join(',')]));
    }
  }
  Object.entries(isPlainObject(options.featureShapes) ? options.featureShapes : {})
    .forEach(([feature, shape]) => appendOption(args, '--feature_shape', `${feature}=${shape}`));
  appendOption(args, '-n', options.dinucleotide);
  appendOption(args, '-w', options.window);
  appendOption(args, '-s', options.step);
  appendOption(args, '--depth_window', options.depthWindow);
  appendOption(args, '--depth_step', options.depthStep);
  appendOption(args, '--plot_title', options.plotTitle);
  appendOption(args, '--plot_title_font_size', options.plotTitleFontSize);
  /** @type {const} */ (['evalue', 'bitscore', 'identity']).forEach((field) => appendOption(args, `--${field}`, options[field]));
  appendOption(args, '--alignment_length', options.alignmentLength);
  if (request.mode === 'circular') {
    appendOption(args, '--species', options.species);
    appendOption(args, '--strain', options.strain);
    appendBooleanOption(
      args,
      options.keepFullDefinitionWithPlotTitle,
      '--keep_full_definition_with_plot_title'
    );
  } else if (Object.hasOwn(options, 'pairwiseMatchStyle')) {
    const configured = options.configOverrides?.['objects.blast_match.style'];
    if (configured === undefined) appendOption(args, '--pairwise_match_style', options.pairwiseMatchStyle);
    else if (String(configured) !== String(options.pairwiseMatchStyle)) {
      throw recipeUnavailable(msg('conflicting pairwise comparison styles cannot be expressed by the current CLI.'));
    }
  }
  appendResourceOptions(args, options, files, colorTablePath);
  appendDepthOptions(args, { ...options, mode: request.mode }, files);
  appendFeatureDensityOptions(args, options);
  appendTrackOptions(args, request);
  appendComparisonOptions(args, request, files, units);
};

/**
 * @param {string[]} args
 * @param {CanonicalRenderRequest} request
 * @param {boolean} [recordsTableUsed]
 */
const appendLayoutOptions = (args, request, recordsTableUsed = false) => {
  /** @type {Partial<CanonicalCircularLayout> & Partial<CanonicalLinearLayout>} */
  const layout = isPlainObject(request.layout) ? request.layout : {};
  if (request.mode === 'linear') {
    appendOption(args, '--linear_record_gap', layout.recordGapPx);
    return;
  }
  if (Object.keys(layout).length === 0) return;
  if (layout.recordLayout === 'one_circle') {
    // The command's own option for the layout; the grid's settings do not apply to it.
    args.push('--one_circle');
    appendOption(args, '--one_circle_gap_degrees', layout.oneCircleGapDegrees);
    appendOption(args, '--one_circle_min_length', layout.oneCircleMinLength);
    if (layout.oneCircleRecordBand === false) args.push('--one_circle_no_record_band');
  } else {
    args.push('--multi_record_canvas');
    appendOption(args, '--multi_record_size_mode', layout.multiRecordSizeMode);
    appendOption(args, '--multi_record_min_radius_ratio', layout.multiRecordMinRadiusRatio);
    appendOption(args, '--multi_record_column_gap_ratio', layout.multiRecordColumnGapRatio);
    appendOption(args, '--multi_record_row_gap_ratio', layout.multiRecordRowGapRatio);
  }
  // One circle and the canvas both draw their records in the order the positions give (`_circular_drawn_order`);
  // a records table carries them as its rows and columns instead.
  if (!recordsTableUsed && Array.isArray(layout.multiRecordPositions)) {
    layout.multiRecordPositions.forEach((position) => appendOption(args, '--multi_record_position', position));
  }
};

// Identity tables name a record by its #index among the materialized records,
// which is its request index only when no input expands to several records.
/**
 * @param {CanonicalRenderRequest} renderRequest
 * @param {RecipeFiles} files
 */
const requireExactRecords = async (renderRequest, files) => {
  for (const record of renderRequest.records) {
    if (record.cardinality === 'exactly_one') continue;
    const source = sourceSpec(record);
    if (await files.resourceRecordCount(source.ids.at(-1), source.countFormat) !== 1) {
      throw identityTableUnavailable(msg('feature placements and feature edits require each input file to hold exactly one record or to have exactly one selected.'));
    }
  }
};

// Export Feature Edits TSV (design Q4 6.4): request featureOverrides rows as the
// Source recipe writes its --feature_override_table, or why no table carries them.
/**
 * @param {Pick<SourceRecipeOptions, 'resources' | 'readResourceRecordCount'> & { renderRequest: CanonicalRenderRequest, rows: readonly CanonicalFeatureOverride[] }} options
 */
export const buildFeatureOverrideTable = async ({
  renderRequest, resources, rows, readResourceRecordCount = null
}) => {
  try {
    await requireExactRecords(renderRequest, createRecipeFiles(resources, {}, null, readResourceRecordCount));
    return { text: featureOverrideTable(renderRequest, rows), reason: null };
  } catch (error) {
    const reason = error instanceof SourceRecipeUnavailable ? /** @type {Reasoned} */ (error).tableReason : undefined;
    if (reason) return { text: '', reason };
    throw error;
  }
};

/**
 * The generated files with the bytes of each resource a File holds, read once
 * (its descriptor holds no text, OV-2612); a file with no bytes makes the
 * recipe unavailable.
 * @param {readonly RecipeGeneratedFile[]} generatedFiles
 * @param {ResourceFileBytesReader | null} readResourceFileBytes
 * @returns {Promise<RecipeGeneratedFile[]>}
 */
const readGeneratedFileBytes = (generatedFiles, readResourceFileBytes) => Promise.all(generatedFiles.map(async (file) => {
  if (!file.resourceId) return file;
  const bytes = readResourceFileBytes ? await readResourceFileBytes(file.resourceId) : null;
  if (!bytes) throw recipeUnavailable(msg('generated helper file "{name}" cannot be materialized.'), { name: file.name });
  const { resourceId: _resourceId, ...materialized } = file;
  // A copy: the File's cached bytes go to the Worker at Generate, which detaches them.
  return { ...materialized, data: bytes.slice() };
}));

/**
 * @typedef {Object} SourceRecipeOptions
 * @property {CanonicalRenderRequest} [renderRequest] Committed render request (schema owned by the session request).
 * @property {Record<string, unknown>} [resources]
 * @property {Record<string, unknown>} [webFiles]
 * @property {Map<string, string>} [generatedFileNameHints]
 * @property {ResourceRecordCounter | null} [readResourceRecordCount]
 * @property {ResourceFileBytesReader | null} [readResourceFileBytes]
 * @property {ResourceTextReader | null} [readResourceText] The text of a resource whose
 *   bytes a File holds; without it, the text of the bytes its descriptor holds.
 * @property {LinearUnitRecords | null} [drawnUnits] The drawn units of a Linear request, as Python's unit plan gave
 *   them to Generate; without them, a request that draws a record in several windows names no comparison by record.
 * @property {RecordPlacePlanner | null} [planRecordPlaces] The Worker helper that numbers the columns of a placed file
 *   drawn whole; without it, such a file has no records table.
 */

/**
 * @param {SourceRecipeOptions} [options]
 * @returns {Promise<SourceRecipe>}
 */
export const buildSourceRecipe = async ({
  renderRequest,
  resources,
  webFiles,
  generatedFileNameHints,
  readResourceRecordCount = null,
  readResourceFileBytes = null,
  readResourceText = null,
  drawnUnits = null,
  planRecordPlaces = null
} = {}) => {
  const mode = String(renderRequest?.mode || '').trim();
  /**
   * @param {SourceRecipeUnavailable} error
   * @returns {SourceRecipe}
   */
  const unavailable = (error) => ({
    available: false,
    mode: mode === 'linear' ? 'linear' : 'circular',
    args: [],
    fileMetadata: new Map(),
    generatedFiles: [],
    semanticCoverage: null,
    unavailableReason: error.message,
    unavailableReasonParts: error.parts
  });
  if (!isPlainObject(renderRequest) || !['circular', 'linear'].includes(mode)) {
    return unavailable(recipeUnavailable(msg('the committed render request is missing or invalid.')));
  }
  try {
    const semanticCoverage = validateCurrentSemanticCoverage(renderRequest);
    const files = createRecipeFiles(resources, webFiles, generatedFileNameHints, readResourceRecordCount);
    /** @type {string[]} */
    const args = [];
    const { recordsTableUsed, cliPositions } = await appendInputArgs(args, renderRequest, files, planRecordPlaces);
    // Python reads a comparison's indexes over the drawn records, one per record of a file drawn whole, while the
    // unit plan (`drawnUnits`) counts that file as one: no comparison can be written for it yet (OV-3272).
    if (cliPositions.some((positions) => positions.length > 1) && (renderRequest.comparisons || []).length > 0) {
      throw recipeUnavailable(msg('a comparison cannot be bound losslessly to its source records.'));
    }
    const placements = renderRequest.diagramOptions?.featurePlacements || [];
    const featureOverrides = renderRequest.diagramOptions?.featureOverrides || [];
    if (placements.length || featureOverrides.length) await requireExactRecords(renderRequest, files);
    if (placements.length) {
      const rows = placements.map((row) => ({
        ...identityTableCells(renderRequest, row, 'placement'),
        placement: row.placement.kind === 'main' ? 'main' : row.placement.side,
        level: row.placement.kind === 'main' ? '' : row.placement.level
      }));
      args.push('--feature_placement_table', files.generatedTextPath('feature-placements.tsv',
        tsv(['record', 'feature_selector', 'placement', 'level'], rows), 'generatedFiles.source_recipe.feature_placements'));
    }
    if (featureOverrides.length) {
      args.push('--feature_override_table', files.generatedTextPath('feature-overrides.tsv',
        featureOverrideTable(renderRequest, featureOverrides), 'generatedFiles.source_recipe.feature_overrides'));
    }
    const colors = renderRequest.diagramOptions?.colors;
    const colorTableId = referencedResourceId(colors?.colorTable || colors?.colorTableFile);
    const { table: cliColorTable, rowMoves } = colorTableId ? cliSpecificColorTable(renderRequest, typeof readResourceText === 'function'
      ? await readResourceText(colorTableId)
      : descriptorText(resources, colorTableId), cliPositions) : { table: null, rowMoves: new Map() };
    appendDiagramOptions(args, renderRequest, files, cliColorTable === null ? undefined : cliColorTable && files.generatedTextPath(
      'specific-colors.tsv', cliColorTable, 'generatedFiles.source_recipe.specific_colors') || null, drawnUnits);
    appendConfigOverrides(args, renderRequest, files, rowMoves);
    appendLayoutOptions(args, renderRequest, recordsTableUsed);
    const generatedFiles = await readGeneratedFileBytes(files.generatedFiles, readResourceFileBytes);
    return {
      available: true,
      // The `includes` test above admitted only these two.
      mode: /** @type {'circular' | 'linear'} */ (mode),
      args,
      fileMetadata: files.fileMetadata,
      generatedFiles,
      semanticCoverage,
      unavailableReason: '',
      unavailableReasonParts: []
    };
  } catch (error) {
    if (error instanceof SourceRecipeUnavailable) return unavailable(error);
    console.warn('Failed to project the committed render into a source CLI recipe.', normalizeUserFacingError(error));
    return unavailable(recipeUnavailable(msg('the committed render cannot be represented safely by the current CLI.')));
  }
};

/** @param {unknown} value */
export const quoteShellArg = (value) => {
  const token = String(value ?? '');
  if (token.length > 0 && SAFE_SHELL_TOKEN_RE.test(token)) return token;
  return `'${token.replace(/'/g, `'\\''`)}'`;
};

/** @param {readonly unknown[] | null | undefined} tokens */
export const buildShellCommand = (tokens) => (Array.isArray(tokens) ? tokens : [])
  .map((token) => quoteShellArg(token))
  .join(' ');

/** @param {unknown} elapsedMs */
export const formatElapsedMs = (elapsedMs) => {
  const ms = Number(elapsedMs);
  if (!Number.isFinite(ms) || ms < 0) return t('n/a');
  if (ms < 1000) return t('{value} ms', { value: Math.round(ms) });
  if (ms < 60_000) return t('{value} s', { value: numberText(ms / 1000, ms < 10_000 ? 2 : 1) });
  const minutes = Math.floor(ms / 60_000);
  const seconds = (ms - minutes * 60_000) / 1000;
  return t('{minutes} min {seconds} s', { minutes, seconds: numberText(seconds, 1) });
};

/** @param {unknown} level */
export const reproducibilityLabel = (level) => {
  const normalized = String(level || '').trim();
  if (normalized === 'source-unavailable') return t('Source recipe unavailable');
  if (normalized === 'canonical-request') return t('Exact replay request (keeps parameter types)');
  if (normalized === 'exact-uploaded-files') return t('Source recipe ready');
  if (normalized === 'requires-helper-files') return t('Source recipe needs helper files');
  if (normalized === 'session-recommended') return t('Source recipe needs helper files');
  return t('Approximate command');
};

/**
 * @param {{ mode: 'circular' | 'linear', args: readonly unknown[] | null | undefined, fileMetadata: FileMetadataSource, generatedBy: string }} options
 */
const projectInvocation = ({ mode, args, fileMetadata, generatedBy }) => {
  const metadata = normalizeFileMetadata(fileMetadata);
  /** @type {RecipeHelperFile[]} */
  const helperFiles = [];
  /** @type {{ argIndex: number, path: string }[]} */
  const unresolvedFileArgs = [];
  const displayArgs = (Array.isArray(args) ? args : []).map((arg, argIndex) => {
    const token = String(arg ?? '');
    const meta = metadata.get(token);
    if (!meta) {
      if (token.startsWith('/')) unresolvedFileArgs.push({ argIndex, path: token });
      return token;
    }
    const displayName = meta.name || fallbackNameFromPath(token);
    if (meta.kind === 'generated') {
      helperFiles.push({ path: meta.path, name: displayName, slot: meta.slot || '' });
    }
    // OV-4120: argparse reads a token that starts with "-" as an option, so such a file is written "./<name>":
    // the same file, in an option that takes one file or several, with the suffix the BED name rule reads.
    // The files the recipe lists keep their names.
    return displayName.startsWith('-') ? `./${displayName}` : displayName;
  });
  /** @type {Map<string, number[]>} */
  const bindingArgIndexesByName = new Map();
  displayArgs.forEach((token, index) => {
    if (!bindingArgIndexesByName.has(token)) bindingArgIndexesByName.set(token, []);
    // The entry was set on the line above when it was missing.
    /** @type {number[]} */ (bindingArgIndexesByName.get(token)).push(index);
  });
  /** @type {{ argIndex: number, slot: string, name: string, originalArgIndex: number }[]} */
  const fixedFileBindings = [];
  const seenBindingKeys = new Set();
  (Array.isArray(args) ? args : []).forEach((arg, originalIndex) => {
    const meta = metadata.get(String(arg ?? ''));
    if (!meta?.slot) return;
    const displayName = meta.name || fallbackNameFromPath(meta.path);
    const indexes = bindingArgIndexesByName.get(displayArgs[originalIndex]) || [];
    const argIndex = indexes.shift();
    if (!Number.isInteger(argIndex)) return;
    const key = `${argIndex}:${meta.slot}`;
    if (seenBindingKeys.has(key)) return;
    seenBindingKeys.add(key);
    // `Number.isInteger` above returned for an undefined index.
    fixedFileBindings.push({ argIndex: /** @type {number} */ (argIndex), slot: meta.slot, name: displayName, originalArgIndex: originalIndex });
  });
  const invocation = {
    schema: 1,
    mode,
    args: displayArgs,
    renderFormats: ['svg'],
    fileBindings: fixedFileBindings.map(({ originalArgIndex: _originalArgIndex, ...binding }) => binding),
    generatedBy,
    sessionExportable: fixedFileBindings.every((binding) => String(binding.slot).startsWith('files.'))
      && unresolvedFileArgs.length === 0
  };
  const commandArgs = ['gbdraw', mode, ...displayArgs];
  return {
    command: buildShellCommand(commandArgs),
    commandArgs,
    invocation,
    helperFiles,
    unresolvedFileArgs
  };
};

/**
 * @param {readonly RecipeGeneratedFile[] | null | undefined} generatedFiles
 * @param {Map<string, RecipeFileMetadata>} allocatedMetadata
 */
const finalizeGeneratedRecipeFiles = (generatedFiles, allocatedMetadata) => {
  /** @param {unknown} pathRaw */
  const finalNameForPath = (pathRaw) => {
    const path = String(pathRaw || '').trim();
    const name = allocatedMetadata.get(path)?.name;
    if (!name) {
      throw recipeUnavailable(msg('a generated helper file has no file name.'));
    }
    return name;
  };
  return (Array.isArray(generatedFiles) ? generatedFiles : []).map((file) => {
    const path = String(file?.path || '').trim();
    const slot = String(file?.slot || '').trim();
    const name = finalNameForPath(path);
    const data = typeof file?.buildData === 'function'
      ? file.buildData(finalNameForPath)
      : file?.data;
    if (!(typeof data === 'string' || data instanceof Uint8Array)) {
      throw recipeUnavailable(msg('generated helper file "{name}" cannot be materialized.'), { name });
    }
    return { path, name, slot, data };
  });
};

// PD-OI-018 revision 4 and D-40: the note a Result made before one E-value scale per genome stored (OV-3143). It
// stays true of that Result, so the tab still shows it.
export const LOSAT_DATABASE_SCOPE_NOTE = msg('LOSAT E-values use the subject source file as the search database, without the query record when both records come from the same file.');
// PD-OI-018 revision 6 (OV-3143): the E-value scale of each LOSAT program, which the Web and the CLI share.
export const LOSAT_EVALUE_SCALE_NOTE = msg('LOSATN and TLOSATX E-values use one scale for each pair of genomes: a genome is the files whose records share a row, with every record of those files counted, drawn or not, so a crop, a window or a split into files does not change them. LOSATP E-values use the proteins of the subject genome as the database size, every protein of every record of its files, drawn or not, so a crop, a window or a split into files does not change them either. For a genome pair whose drawn records are each the whole of a one-record file, LOSAT keeps its own scale, which it adjusts for the length of a hit, so that pair\'s E-values differ slightly from those of the same genomes cropped. A genome pair whose search space is past the largest LOSAT reads is searched per file, with a warning.');
// The same scale for Circular similarity rings: the reference genome against each ring's genome.
export const LOSAT_RING_EVALUE_SCALE_NOTE = msg('LOSATN and TLOSATX similarity ring E-values use one scale for each ring: the reference genome is the files of the drawn records and the ring\'s genome is the files of that ring, with every record of those files counted, drawn or not, so a crop, the records drawn or a split into files does not change them. For a ring whose genome and the reference genome are each a one-record file, LOSAT keeps its own scale, which it adjusts for the length of a hit, so that ring\'s E-values differ slightly from those of the same genomes split into files. A ring whose search space is past the largest LOSAT reads is searched per file, with a warning.');
const SOURCE_HELPER_FILE_NOTE = msg('The Source recipe references a browser-generated file: {files}. Use "Download reproducibility files" to save it next to the uploaded inputs before running the command in a terminal.');
const SOURCE_HELPER_FILES_NOTE = msg('The Source recipe references browser-generated files: {files}. Use "Download reproducibility files" to save them next to the uploaded inputs before running the command in a terminal.');
const UNMAPPED_PATHS_NOTE = msg('Some browser virtual paths could not be mapped to visible file names, so this command is only an approximation.');

/**
 * The notes the Run info tab shows, as shown texts: the one owner of that choice. The stored Run info keeps every
 * note (`reproducibility.notes` and `noteParts`, unchanged); the tab shows only the notes a reader acts on, and
 * says what a Source recipe helper needs in one line, one counted sentence (`tn`) whose count the stored note
 * carries, so a language words one, two or more files its own way. A note is known by its message key, the
 * identity its part carries.
 * @param {readonly ErrorTextPart[]} noteParts the stored `reproducibility.noteParts`
 * @returns {string[]}
 */
export const shownRunInfoNotes = (noteParts) => noteParts.flatMap((part) => {
  if (part.text === SOURCE_HELPER_FILE_NOTE || part.text === SOURCE_HELPER_FILES_NOTE) {
    // `buildRunInfo` is the one writer of these two notes, and it gives each the `HelperFileList` of its files; Run info
    // lives only in this page's memory, so no other note carries these keys.
    const { files, count } = /** @type {HelperFileList} */ (part.params);
    return [tn(count, 'Needs the file {files} from "Download reproducibility files"', 'Needs the files {files} from "Download reproducibility files"',
      { files: errorValueText(files) })];
  }
  return [UNMAPPED_PATHS_NOTE, LOSAT_EVALUE_SCALE_NOTE, LOSAT_RING_EVALUE_SCALE_NOTE, LOSAT_DATABASE_SCOPE_NOTE].includes(part.text)
    ? [errorText([part])] : [];
});

/** @type {Readonly<Record<string, string>>} */
const LOSAT_RUNTIME_NAMES = Object.freeze({ losat: 'LOSAT', 'ncbi-blast': 'NCBI BLAST+' });

// One line per search runtime: program, runtime kind, version and source, plus
// the executable path that CLI Sessions record (design D9/D10).
/**
 * @param {SavedLosatRuntime} runtime
 * @returns {ErrorTextPart[]}
 */
const losatRuntimeParts = ({ program, kind, version, source, path }) => {
  if (!kind) return [{ text: msg('{program}: runtime not recorded'), params: { program } }];
  const name = LOSAT_RUNTIME_NAMES[kind] || kind;
  const origins = [source, path ?? ''].filter(Boolean);
  const origin = origins.join(', ');
  if (version) return [{ text: `${program}: ${name} ${version}${origin ? ` (${origin})` : ''}`, verbatim: true }];
  return [origin
    ? { text: msg('{program}: {name}, version not recorded ({origin})'), params: { program, name, origin: { items: origins } } }
    : { text: msg('{program}: {name}, version not recorded'), params: { program, name } }];
};

// The distinct runtimes of the displayed raw LOSAT entries of a run, Web or
// CLI made. Entries saved before runtimes were recorded show "not recorded".
/**
 * @param {readonly (Partial<Pick<LosatCacheInfoEntry, 'key' | 'display'>> | null | undefined)[] | null | undefined} cacheInfo
 *   The cache info rows; a row a Session load stored holds the saved key unchecked.
 * @param {{ get(key: unknown): RawLosatCacheEntry | undefined } | null | undefined} cacheMap
 */
export const summarizeLosatRuntimes = (cacheInfo, cacheMap) => {
  const runtimes = new Map();
  (Array.isArray(cacheInfo) ? cacheInfo : []).forEach((info) => {
    if (!info?.key || info.display === false) return;
    const entry = cacheMap?.get?.(info.key);
    if (!entry || typeof entry !== 'object') return;
    // An entry's `runtime` that is an object is read as the runtime record, each field unchecked.
    const runtime = entry.runtime && typeof entry.runtime === 'object' ? /** @type {LosatCacheRuntime} */ (entry.runtime) : null;
    const record = {
      program: String(runtime?.program || entry.program || ''),
      kind: runtime ? String(runtime.kind || '') : '',
      version: runtime?.version == null ? null : String(runtime.version),
      source: runtime ? String(runtime.source || '') : '',
      path: runtime?.path ? String(runtime.path) : null
    };
    const identity = JSON.stringify(record);
    if (!runtimes.has(identity)) {
      const textParts = losatRuntimeParts(record);
      runtimes.set(identity, { ...record, text: renderErrorText(textParts), textParts });
    }
  });
  /** @type {LosatRuntimeLine[]} */
  const lines = Array.from(runtimes.values());
  return lines;
};

/**
 * @typedef {Object} RunInfoOptions
 * @property {string} [mode]
 * @property {string[]} [args]
 * @property {SourceRecipe | null} [sourceRecipe] Result of buildSourceRecipe.
 * @property {string[]} [exactReplayArgs]
 * @property {any} [fileMetadata] Map or entries of uploaded and generated file metadata.
 * @property {number} [elapsedMs]
 * @property {number} [resultCount]
 * @property {string} [startedAtIso]
 * @property {string} [generatedBy]
 * @property {boolean} [losatComparisons] Whether LOSAT searched the comparisons (Linear) or the similarity rings (Circular).
 * @property {LosatRuntimeLine[]} [losatRuntimes]
 * @property {any[]} [featureIdentityNotices]
 */

/**
 * @typedef {SessionCliInvocation & { mode: 'circular' | 'linear', fileBindings: { argIndex: number, slot: string, name: string }[], sessionExportable: boolean }} RunInfoInvocation The CLI invocation of a command (the Session's `cliInvocation`), with its file arguments shown by visible name.
 */

/**
 * @typedef {object} RunInfoSourceRecipe The Source recipe of a Run info, which the Run info tab shows.
 * @property {boolean} available
 * @property {string} command '' when unavailable
 * @property {string[]} commandArgs
 * @property {RunInfoInvocation | null} invocation
 * @property {RecipeHelperFile[]} helperFiles
 * @property {{ status: 'unavailable' | 'requires-generated-helper-files' | 'ready-with-original-files' }} reproducibility
 * @property {string} unavailableReason the English reason; '' when available
 * @property {ErrorTextPart[]} unavailableReasonParts the parts `unavailableReason` is made of, never empty when
 *   `available` is false (the Run info tab shows them in the UI language); empty when available
 * @typedef {object} RunInfo What `buildRunInfo` records of one Generate.
 * @property {number} schema
 * @property {'circular' | 'linear'} mode
 * @property {string} startedAtIso
 * @property {number} elapsedMs
 * @property {number} resultCount
 * @property {LosatRuntimeLine[]} losatRuntimes
 * @property {string} command
 * @property {string[]} commandArgs
 * @property {string} sessionCommand
 * @property {RunInfoInvocation | null} invocation
 * @property {RunInfoSourceRecipe} sourceRecipe
 * @property {{ available: boolean, command: string, commandArgs: string[], helperFiles: RecipeHelperFile[], reproducibility: { status: 'available' | 'unavailable' } }} exactReplay
 * @property {RecipeHelperFile[]} helperFiles
 * @property {{ available: boolean, sourceRecipeFiles: RecipeHelperFile[], exactReplayFiles: RecipeHelperFile[], description: string, descriptionParts: ErrorTextPart[] }} downloadBundle
 * @property {{ level: string, notes: string[], noteParts: ErrorTextPart[] }} reproducibility
 */

/**
 * @param {RunInfoOptions} [options]
 * @returns {RunInfo}
 */
export const buildRunInfo = ({
  mode,
  args,
  sourceRecipe,
  exactReplayArgs,
  fileMetadata,
  elapsedMs,
  resultCount,
  startedAtIso,
  generatedBy = 'gbdraw-web',
  losatComparisons = false,
  losatRuntimes = [],
  featureIdentityNotices = []
} = {}) => {
  const normalizedMode = String(mode || '').trim() === 'linear' ? 'linear' : 'circular';
  // R12: the CLI tables reject a row whose feature the source does not have,
  // while the render reports it as an `unresolved` notice and draws without it.
  const unresolvedIdentity = sourceRecipe?.available !== false
    && (Array.isArray(featureIdentityNotices) ? featureIdentityNotices : [])
      .some((notice) => notice?.status === 'unresolved');
  if (unresolvedIdentity && Array.isArray(sourceRecipe?.generatedFiles)) sourceRecipe.generatedFiles.splice(0);
  let sourceAvailable = sourceRecipe?.available !== false && !unresolvedIdentity;
  /** @type {ErrorTextPart[]} */
  let sourceUnavailableParts = unresolvedIdentity
    ? unavailableParts({ text: msg('a feature edit or placement names a feature that the source does not have.') })
    : [];
  if (!sourceUnavailableParts.length && sourceRecipe?.available === false) sourceUnavailableParts = sourceRecipe.unavailableReasonParts;
  if (!sourceUnavailableParts.length) sourceUnavailableParts = [{ text: RECIPE_UNAVAILABLE }];
  const sourceMetadata = unresolvedIdentity ? new Map() : normalizeFileMetadata(
    sourceRecipe?.fileMetadata || fileMetadata
  );
  const allExactMetadata = normalizeFileMetadata(fileMetadata);
  const exactPaths = new Set((Array.isArray(exactReplayArgs) ? exactReplayArgs : []).map(String));
  const exactMetadata = new Map(
    Array.from(allExactMetadata).filter(([path]) => exactPaths.has(path))
  );
  let allocatedMetadata;
  /** @type {RecipeGeneratedFile[]} */
  let finalizedGeneratedFiles = [];
  try {
    allocatedMetadata = allocateVisibleFilenames({
      sourceMetadata,
      exactMetadata,
      sourceAvailable
    });
    if (sourceAvailable) {
      finalizedGeneratedFiles = finalizeGeneratedRecipeFiles(
        sourceRecipe?.generatedFiles,
        allocatedMetadata.source
      );
      if (Array.isArray(sourceRecipe?.generatedFiles)) {
        sourceRecipe.generatedFiles.splice(
          0,
          sourceRecipe.generatedFiles.length,
          ...finalizedGeneratedFiles
        );
      }
    }
  } catch (error) {
    if (!(error instanceof SourceRecipeUnavailable)) throw error;
    sourceAvailable = false;
    sourceUnavailableParts = error.parts;
    allocatedMetadata = allocateVisibleFilenames({
      sourceMetadata: new Map(),
      exactMetadata,
      sourceAvailable: false
    });
  }
  const source = sourceAvailable
    ? projectInvocation({
        mode: normalizedMode,
        args: Array.isArray(sourceRecipe?.args) ? sourceRecipe.args : args,
        fileMetadata: allocatedMetadata.source,
        generatedBy
      })
    : {
        command: '', commandArgs: [], helperFiles: [], unresolvedFileArgs: [], invocation: null
      };
  const exact = Array.isArray(exactReplayArgs)
    ? projectInvocation({
        mode: normalizedMode,
        args: exactReplayArgs,
        fileMetadata: allocatedMetadata.exact,
        generatedBy
      })
    : null;
  const recipeGeneratedHelpers = (Array.isArray(sourceRecipe?.generatedFiles)
    ? finalizedGeneratedFiles
    : [])
    .map(({ path, name, slot }) => ({ path, name, slot }))
    .filter((file) => file.path && file.name);
  const sourceHelpers = Array.from(new Map(
    [...source.helperFiles, ...recipeGeneratedHelpers]
      .map((helper) => [`${helper.path}:${helper.slot}`, helper])
  ).values());
  const helperFiles = Array.from(new Map(
    [...sourceHelpers, ...(exact?.helperFiles || [])]
      .map((helper) => [`${helper.path}:${helper.slot}`, helper])
  ).values());
  const hasLosatHelpers = sourceHelpers.some(
    (helper) => /losat|blast/i.test(`${helper.slot} ${helper.name}`)
  );
  const sourceHelperList = helperFileList(sourceHelpers);
  const exactHelperList = helperFileList(exact?.helperFiles);
  // Each note is one part (one or two sentences of one key).
  /** @type {ErrorTextPart[]} */
  const noteParts = [];
  let level = 'exact-uploaded-files';
  if (!sourceAvailable) {
    level = 'source-unavailable';
    noteParts.push(...sourceUnavailableParts);
    if (exact) noteParts.push({ text: msg('Exact replay remains available from the committed canonical session.') });
  } else if (sourceHelpers.length > 0) {
    level = hasLosatHelpers ? 'session-recommended' : 'requires-helper-files';
    // The count goes with the note, so the tab's one line words the file or files in every language (`shownRunInfoNotes`).
    noteParts.push({ text: sourceHelperList.count === 1 ? SOURCE_HELPER_FILE_NOTE : SOURCE_HELPER_FILES_NOTE, params: sourceHelperList });
    noteParts.push({
      text: msg('To get the uploaded inputs, results, and LOSAT cache back in the web app, save the Session (a .gbdraw file) and load it again; you do not need to keep these TSV files for that.')
    });
  }
  if (source.unresolvedFileArgs.length > 0) {
    level = 'pseudo';
    noteParts.push({ text: UNMAPPED_PATHS_NOTE });
  }
  if (noteParts.length === 0) {
    noteParts.push({ text: msg('The Source recipe can be rerun with the uploaded file names shown here.') });
  }
  if (losatComparisons) {
    noteParts.push({ text: normalizedMode === 'circular' ? LOSAT_RING_EVALUE_SCALE_NOTE : LOSAT_EVALUE_SCALE_NOTE });
  }
  if (exact && exact.helperFiles.length > 0) {
    noteParts.push({
      text: exactHelperList.count === 1
        ? msg('Exact replay references {files}, which is included in "Download reproducibility files".')
        : msg('Exact replay references {files}, which are included in "Download reproducibility files".'),
      params: { files: exactHelperList.files }
    });
  }
  /** @type {ErrorTextPart[]} */
  const descriptionParts = [
    sourceAvailable
      ? (
          sourceHelpers.length > 0
            ? { text: sourceHelperList.count === 1 ? msg('Source recipe helper file: {files}.') : msg('Source recipe helper files: {files}.'),
              params: { files: sourceHelperList.files } }
            : { text: msg('The Source recipe uses only the original source files.') }
        )
      : { text: msg('The Source recipe is unavailable.') },
    exact && exact.helperFiles.length > 0
      ? { text: exactHelperList.count === 1 ? msg('Exact replay file: {files}.') : msg('Exact replay files: {files}.'),
        params: { files: exactHelperList.files } }
      : { text: msg('No Exact replay file is available.') }
  ];

  return {
    schema: 1,
    mode: normalizedMode,
    startedAtIso: startedAtIso || new Date().toISOString(),
    elapsedMs: Number.isFinite(Number(elapsedMs)) ? Number(elapsedMs) : 0,
    resultCount: Number.isFinite(Number(resultCount)) ? Number(resultCount) : 0,
    losatRuntimes: Array.isArray(losatRuntimes) ? losatRuntimes.map((runtime) => ({ ...runtime })) : [],
    command: source.command,
    commandArgs: source.commandArgs,
    sessionCommand: exact?.command || '',
    invocation: source.invocation,
    sourceRecipe: {
      available: sourceAvailable,
      command: source.command,
      commandArgs: source.commandArgs,
      invocation: source.invocation,
      helperFiles: sourceHelpers,
      reproducibility: {
        status: !sourceAvailable
          ? 'unavailable'
          : (sourceHelpers.length > 0 ? 'requires-generated-helper-files' : 'ready-with-original-files')
      },
      unavailableReason: sourceAvailable ? '' : renderErrorText(sourceUnavailableParts),
      unavailableReasonParts: sourceAvailable ? [] : sourceUnavailableParts
    },
    exactReplay: {
      available: Boolean(exact),
      command: exact?.command || '',
      commandArgs: exact?.commandArgs || [],
      helperFiles: exact?.helperFiles || [],
      reproducibility: { status: exact ? 'available' : 'unavailable' }
    },
    helperFiles,
    downloadBundle: {
      available: helperFiles.length > 0,
      sourceRecipeFiles: sourceHelpers,
      exactReplayFiles: exact?.helperFiles || [],
      description: renderErrorText(descriptionParts),
      descriptionParts
    },
    reproducibility: {
      level,
      notes: noteParts.map((part) => renderErrorText([part])),
      noteParts
    }
  };
};
