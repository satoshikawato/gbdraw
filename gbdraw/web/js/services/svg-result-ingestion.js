// @ts-check
/** @import { FeatureCatalogAdmission } from './feature-catalog.js' */
/** @import { FeatureRowKeys, LegendRowReach, PythonLegendKey, PythonLegendRow, RenderedFeatureId } from './legend-svg.js' */
/** @import { RenderedIdentityCollection } from './session-feature-metadata.js' */
/** @import { FeatureTypeColors, LegendRowFeature, ResultRenderedFeatures, SpecificColorRule } from './specific-color-rules.js' */
/** @import { SvgSanitizer } from './svg-sanitization.js' */
/** @import { LabelSourceRow } from './preview-affordances.js' */
/** @import { DecodedSvgDocument, HeldSegment } from './current-worker-result-source.js' */
import {
  AUTO_FEATURE_UNDERLAY_STROKE,
  FEATURE_PART_CONNECTOR,
  FEATURE_SELECTOR,
  featureStrokeElements,
  filterFeatureFillTargets,
  getFeatureIdentity,
  getFeaturePart,
  isAutoFeatureUnderlay
} from './feature-dom.js';
import {
  drawnLegendRowName,
  getAllFeatureLegendGroups,
  getLegendEntrySwatch as legendSwatch,
  legendRowsFeatureStrokes,
  legendRowName,
  legendRowShown,
  legendRowSwatch,
  legendStrokeRowKey,
  LEGEND_MERGED_ROW,
  namedLegends,
  moveLegendEntryToAnchor,
  orderLegendEntries,
  ownStrokeFieldsOf,
  pythonLegendKey,
  pythonLegendRows,
  pythonOrderedLegendRows,
  resultSvgRoot,
  savedRowStroke,
  styledLegendCaptions,
  recordedGroupOrder,
  setsFeatureStroke,
  SPECIFIC_COLOR_FILE_OWNER,
  writeDrawnLegendRowName
} from './legend-svg.js';
import { legendEntryKey } from './drawing/paint.js';
import { isCurrentWorkerGenerationResponse, SEGMENTS } from './current-worker-result-source.js';
import { diagnosticError } from '../utils/error-normalization.js';
import { drawnLegendNames } from './legend-row-names.js';
import { captionedRuleRows, drawnFeatureRowKeys, otherFeatureRowKey, resultLegendRowContexts } from './specific-color-rules.js';
import { htmlWrittenAsXml, sanitizeSvgContent, unwrapSvgFragment, wrapSvgFragment } from './svg-sanitization.js';
import { LEGEND_ORDER_RECORD, RESULT_BASE_SELECTOR, resultBaseAttribute } from './result-paint-bases.js';
import { serializeCleanSvg } from './svg-serialization.js';
import { LABEL_EDITABLE_ATTRIBUTE, recordLabelSourceTexts } from './preview-affordances.js';
import { ownEntry } from '../utils/own-entry.js';
import { browserColorSpelling, cssTrim, samePaint } from '../utils/color-utils.js';
import { decodeAttributeText } from './svg-transform.js';
import { toRaw } from '../utils/vue-raw.js';
import { collectRenderedFeatureIdentitiesFromSvgRoot } from './session-feature-metadata.js';
import { overrideKeyTargets } from './feature-identity.js';
import { normalizeSvgResultIds } from './svg-result-normalization.js';
import {
  recordSessionLifecycleEvent,
  recordStructuralMetric
} from './runtime-test-hooks.js';

// These symbols are intentionally module-private. A JSON/Session round trip can
// preserve Result data, but cannot reproduce runtime source or commit provenance.
const RESULT_SOURCE = Symbol('gbdraw.svgResultSource');
const COMMITTED_SVG_RESULT = Symbol('gbdraw.committedSvgResult');

const SVG_RESULT_SOURCE_CLASSES = Object.freeze({
  CURRENT_WORKER: 'current-worker',
  CURRENT_SESSION: 'current-session',
  LEGACY_IMPORT: 'legacy-import'
});

let nextResultIdentity = 1;

/** @param {unknown} value */
const text = (value) => String(value ?? '').trim();

/**
 * The root of a parsed Result SVG: `parseSanitizedSvg` admits only a document
 * whose root element is an `<svg>` in the SVG namespace (`resultSvgRoot`).
 * @typedef {SVGSVGElement} SvgResultRoot
 */

/**
 * One Result of a Worker response or a Session before its admission: its
 * `name` and its SVG text (`content`), or for a decoded Generate reply (Python's
 * `WebRenderResult`) its `document` and, under `SEGMENTS`, the held segments it
 * names. A History checkpoint's Result is already committed: it holds its
 * runtime state under `COMMITTED_SVG_RESULT`. Other members of a saved Result
 * pass through unread.
 * @typedef {{
 *   name: string,
 *   content?: string,
 *   document?: Readonly<DecodedSvgDocument>,
 *   [COMMITTED_SVG_RESULT]?: CommittedSvgState,
 *   [SEGMENTS]?: ReadonlyMap<string, Readonly<HeldSegment>>
 * }} SvgResultCandidate
 */
/**
 * An admitted Result, the element of the app state's `results`: its `name`,
 * its sanitized SVG text (`content`), its runtime state under
 * `COMMITTED_SVG_RESULT` and, for a Worker document, the sanitized segment of
 * each revision under `SEGMENTS`.
 * @typedef {{
 *   name: string,
 *   content: string,
 *   [COMMITTED_SVG_RESULT]?: CommittedSvgState,
 *   [SEGMENTS]?: ReadonlyMap<string, Readonly<HeldSegment>>
 * }} SvgResultEntry
 */

/**
 * The preview owner's reader of the Results (`currentResults` of
 * app/preview-runtime.js): the displayed Result's edits are written into its
 * text before the Results are returned (R1, R13).
 * @typedef {() => SvgResultEntry[]} CurrentResultsPort
 */

/**
 * What a Result's metadata holds once it is committed (`metadataFromCatalogAdmission`,
 * `ingestSvgResult`). A legacy import has no `legendRowFacts`.
 * @typedef {object} CommittedSvgResultMetadata
 * @property {RenderedIdentityCollection} renderedFeatureIdentities
 * @property {string} sourceClass
 * @property {readonly string[] | null | undefined} selectedFeatureTypes
 * @property {SvgLegendRowFacts | null} [legendRowFacts]
 */

/**
 * The runtime state of a committed Result, never persisted.
 * @typedef {object} CommittedSvgState
 * @property {number} identity
 * @property {number} lineage The identity of the first Result of its line: a
 *   label rerender's Result continues the line of the Result it replaces at its
 *   index; any other admission starts one (`lineage === identity`).
 * @property {boolean} mounted
 * @property {string} mountedContent The markup the mounted preview was built from; never read as the Result's text.
 * @property {CommittedSvgResultMetadata} metadata
 */

/**
 * Where an admission is: the phase it reports and the Result it handles.
 * @typedef {{ phase: string, resultIndex: number }} SvgAdmissionSite
 */

/**
 * A caller's rewrite of one parsed Result SVG. The return value is ignored.
 * A transform that returns false changed nothing; any other value counts as a change (OV-345).
 * @typedef {(svg: SvgResultRoot, context: { result: SvgResultCandidate, resultIndex: number }) => unknown} SvgResultTransform
 */

/**
 * What a Legend row stroke reaches in one Result: the editor intent's lists,
 * and the row each feature the Result draws is in, keyed against Python's rows
 * of the Result the executor styles (`pythonLegendRows`, read once per pass).
 * @typedef {LegendRowReach & { featureRows: (pythonRows: ReadonlyMap<PythonLegendKey, PythonLegendRow>) => FeatureRowKeys }} LegendStrokeReach
 */

/**
 * A stroke on a Legend row: its swatch, and the features the row reaches in
 * the Result, which the executor finds by the row each feature is in (OV-288).
 * @typedef {object} LegendStrokeOperation
 * @property {PythonLegendKey} caption The row: Python's key, or an editor row's own key.
 * @property {string} strokeColor Empty: the operation sets no color.
 * @property {number | null} strokeWidth Null: the operation sets no width.
 * @property {boolean} [allowMissing]
 * @property {LegendStrokeReach} reach
 */

/**
 * A stroke an edit gives one feature: the feature's own stroke edit, or its
 * Legend row's.
 * @typedef {object} FeatureStrokeEdit
 * @property {string} renderedId
 * @property {string} strokeColor Empty: the edit sets no color.
 * @property {number | null} strokeWidth Null: the edit sets no width.
 */

/**
 * One Result's compiled editor operations. The planner is app/candidate-render.js;
 * this module declares the shape it applies.
 * A live feature fill of `color: null` keeps the fill the Result shows.
 * @typedef {Record<
 *   'featureFills' | 'featureVisibility' | 'labelText' | 'labelVisibility'
 *   | 'legendFills' | 'legendRenames' | 'legendDeletes' | 'legendAdds' | 'legendOrder',
 *   readonly Record<string, any>[]
 * > & {
 *   featureStrokes: readonly FeatureStrokeEdit[], legendStrokes: readonly LegendStrokeOperation[],
 *   callerTransforms: readonly SvgResultTransform[]
 * }} SvgMutationOperations
 */

/**
 * @typedef {object} SvgMutationPlan
 * @property {'EMPTY' | 'MUTATING'} kind
 * @property {readonly SvgMutationOperations[]} operationsByResult One entry per Result.
 * @property {number} [legacyNormalizationCount] The Results whose transform is a
 *   legacy normalization (`createSavedResultPlan`).
 */

/**
 * A classified Result list: the output of `createCurrentSessionResultSource` or
 * `createLegacyImportResultSource`, the only input of the session and legacy
 * admissions.
 * @typedef {object} SvgResultSource
 * @property {string} sourceClass
 * @property {SvgResultCandidate[]} results
 * @property {FeatureCatalogAdmission | null} catalogAdmission Set for a current source only.
 * @property {readonly SvgLegendRowFacts[] | null} [legendRows] Python's Legend row facts, one per Result; set for a current generated source only.
 */

/**
 * Python's Legend row facts for one Result: the row keys its Legend drew, and the
 * feature rows the draft removed there.
 * @typedef {object} SvgLegendRowFacts
 * @property {ReadonlySet<string>} drawn
 * @property {ReadonlySet<string>} suppressed
 */

/**
 * The DOM services and request facts an admission reads. A missing sanitizer
 * or parser falls back to the page's DOMPurify and DOMParser.
 * @typedef {object} SvgAdmissionRuntime
 * @property {SvgSanitizer} [sanitizer] DOMPurify, or an object with `sanitize(svg, options)`.
 * @property {typeof DOMParser} [parser] A DOMParser constructor.
 * @property {readonly string[] | null} [selectedFeatureTypes] The feature types of the request that drew the Results.
 */

/**
 * `replacedResults`: the Results a label rerender draws again, whose lines its
 * Results continue at the same index.
 * @typedef {SvgAdmissionRuntime & {
 *   catalogAdmission: FeatureCatalogAdmission,
 *   mutationPlan: SvgMutationPlan,
 *   replacedResults?: readonly SvgResultEntry[] | null
 * }} CurrentGeneratedAdmissionOptions
 */

/**
 * The checks a drawing's display runs on a saved Result it shows (OV-4564): Load runs them on each Result
 * it admits, after the plan's transforms (`runDisplayChecks`), so a set its drawing cannot show is dropped and listed
 * before the dialog (A20) instead of failing once the drawing is opened. The display reads the Result's Legend rows
 * by key (the mutation index's `legends()`, which `reconcileMountedResult` reads) and reads its composition
 * (`bindsComposition`: the binding and each target's leading translate, `readComposition`, where
 * `mountBindsComposition` says the mount of a Result of `sourceClass` binds it; null where Load has no composition
 * root port).
 * @typedef {{ bindsComposition: ((svg: SvgResultRoot, sourceClass: string) => void) | null }} SavedResultDisplayChecks
 */

/**
 * `displayChecks` null: a Result Load shows only until it admits its set again (the stored figure).
 * @typedef {SvgAdmissionRuntime & { mutationPlan: SvgMutationPlan, displayChecks: SavedResultDisplayChecks | null }} CurrentSessionAdmissionOptions
 */

/**
 * `displayChecks` null: a Result whose display Load does not check (a History checkpoint's, which the display showed
 * already; the stored figure's, which Load admits again with the checks).
 * @typedef {SvgAdmissionRuntime & {
 *   transformSvg?: SvgResultTransform | null,
 *   displayChecks: SavedResultDisplayChecks | null
 * }} LegacyImportAdmissionOptions
 */

/**
 * @param {SvgResultCandidate | null | undefined} result
 * @returns {CommittedSvgState | null}
 */
const committedState = (result) => (
  result && typeof result === 'object' && result[COMMITTED_SVG_RESULT]
    ? result[COMMITTED_SVG_RESULT]
    : null
);

/**
 * @param {unknown} results
 * @returns {SvgResultCandidate[]}
 */
const requireResultList = (results) => {
  if (!Array.isArray(results)) {
    throw new Error('The diagram engine returned an invalid Result list.');
  }
  results.forEach((result) => {
    if (!result || typeof result !== 'object' || Array.isArray(result)) {
      throw new Error('The diagram engine returned an invalid SVG Result.');
    }
  });
  return results;
};

/**
 * @param {FeatureCatalogAdmission | null | undefined} admission
 * @param {unknown} results
 * @returns {FeatureCatalogAdmission}
 */
const requireAlignedCatalogAdmission = (admission, results) => {
  if (
    !admission
    || !Array.isArray(admission.resultNames)
    || !(admission.renderedTargetsByOverrideKey instanceof Map)
    || !(admission.resultIndexesByRenderedId instanceof Map)
    || !Array.isArray(admission.renderedIdentitiesByResult)
  ) {
    throw new Error('Current SVG Result admission requires an admitted feature catalog.');
  }
  const logicalResults = requireResultList(results);
  if (
    admission.resultNames.length !== logicalResults.length
    || admission.resultNames.some((name, index) => name !== text(logicalResults[index]?.name))
  ) {
    throw new Error('Current SVG Results do not align with the admitted feature catalog.');
  }
  return admission;
};

/**
 * @param {string} sourceClass
 * @param {SvgResultCandidate[]} results
 * @param {FeatureCatalogAdmission | null} [catalogAdmission]
 * @param {readonly SvgLegendRowFacts[] | null} [legendRows]
 * @returns {SvgResultSource}
 */
const createRuntimeSource = (
  sourceClass,
  results,
  catalogAdmission = null,
  legendRows = null
) => Object.freeze({
  [RESULT_SOURCE]: true,
  sourceClass,
  results,
  catalogAdmission,
  legendRows
});

const invalidResult = () => diagnosticError('RESULT_INVALID', {}, { stage: 'result-admission' });

// Python's Legend row facts for each Result (`metadata.legendRows`): the row keys
// its Legend drew, and the feature rows its records can name that the draft did not
// draw (hidden or recaptioned features). They are read for one admission and never
// persisted. Without them (a replayed Session, a stub) a required row stays required.
/**
 * @param {unknown} legendRows
 * @param {SvgResultCandidate[]} results
 * @returns {readonly SvgLegendRowFacts[] | null}
 */
const normalizeLegendRowFacts = (legendRows, results) => {
  if (legendRows === undefined) return null;
  /** @param {unknown} list */
  const keys = (list) => (
    Array.isArray(list) && list.every((key) => typeof key === 'string') ? new Set(list) : null
  );
  if (!Array.isArray(legendRows) || legendRows.length !== results.length) throw invalidResult();
  return Object.freeze(legendRows.map((row, index) => {
    const drawn = keys(row?.drawn);
    const suppressed = keys(row?.suppressed);
    if (!drawn || !suppressed || row.resultIndex !== index || row.resultName !== text(results[index]?.name)) {
      throw invalidResult();
    }
    return Object.freeze({ drawn, suppressed });
  }));
};

// Whether Python reports Legend key `key` in the facts of one of the Results: as a row
// it drew there, or as a row the draft removed there (suppressed). A key no Result
// reports is stale: no row of Python's has it any more (a rule removed or recaptioned,
// a row renamed while it was deleted). Admission and Restore read staleness here only.
/** @param {readonly SvgLegendRowFacts[]} legendRows @param {string} key */
const legendKeyReported = (legendRows, key) => legendRows.some((row) => row.drawn.has(key) || row.suppressed.has(key));

// A required Legend row that Result `resultIndex` does not contain may be absent when
// Python reports it as removed by the draft there (suppressed), or as belonging to
// another Result of the batch (drawn or suppressed there). A row Python drew in this
// Result must be present, and a stale key stays required (OV-46, OV-63).
/**
 * @param {readonly SvgLegendRowFacts[] | null | undefined} legendRows
 * @param {number} resultIndex
 * @param {string} caption
 * @returns {boolean}
 */
const legendRowMayBeAbsent = (legendRows, resultIndex, caption) => {
  if (!legendRows) return false;
  if (legendRows[resultIndex].drawn.has(caption)) return false;
  return legendKeyReported(legendRows, caption);
};

/**
 * Classify persisted current-session Results without granting current-worker
 * provenance. The catalog keeps this path parse-free and preserves lazy Worker use.
 */
/**
 * @param {SvgResultCandidate[]} results
 * @param {FeatureCatalogAdmission} catalogAdmission
 * @returns {SvgResultSource}
 */
export const createCurrentSessionResultSource = (results, catalogAdmission) => (
  createRuntimeSource(
    SVG_RESULT_SOURCE_CLASSES.CURRENT_SESSION,
    requireResultList(results),
    requireAlignedCatalogAdmission(catalogAdmission, results)
  )
);

/** Classify persisted historical input as the sole compatibility-normalization source. */
/**
 * @param {SvgResultCandidate[]} results
 * @returns {SvgResultSource}
 */
export const createLegacyImportResultSource = (results) => (
  createRuntimeSource(
    SVG_RESULT_SOURCE_CLASSES.LEGACY_IMPORT,
    requireResultList(results)
  )
);

/**
 * @param {(SvgResultSource & { [RESULT_SOURCE]?: true }) | null | undefined} source
 * @param {string} sourceClass
 * @returns {SvgResultSource}
 */
const requireSource = (source, sourceClass) => {
  if (!source?.[RESULT_SOURCE] || source.sourceClass !== sourceClass) {
    throw new Error(`SVG Result source must be classified as ${sourceClass}.`);
  }
  return source;
};

/**
 * @param {string} content
 * @param {typeof DOMParser} [parser]
 * @returns {SvgResultRoot}
 */
const parseSanitizedSvg = (
  content,
  parser = globalThis.DOMParser || globalThis.window?.DOMParser
) => {
  if (typeof parser !== 'function') {
    throw new Error('SVG parsing is unavailable.');
  }
  const svg = resultSvgRoot(content, parser);
  if (!svg) throw new Error('The diagram engine returned malformed SVG content.');
  return svg;
};

/**
 * @param {SvgResultEntry} result
 * @param {CommittedSvgResultMetadata} metadata
 * @param {SvgResultEntry | null} [replaced] The Result whose line this one continues.
 */
const markCommitted = (result, metadata, replaced = null) => {
  const identity = nextResultIdentity++;
  result[COMMITTED_SVG_RESULT] = {
    identity,
    lineage: committedState(replaced)?.lineage ?? identity,
    mounted: false,
    mountedContent: result.content,
    metadata
  };
  return result;
};

/**
 * @param {SvgResultEntry} result
 * @param {CommittedSvgResultMetadata} metadata
 * @param {SvgResultEntry | null} [replaced]
 */
const commitCatalogBackedResult = (result, metadata, replaced = null) => markCommitted(result, metadata, replaced);

/** @param {unknown} content */
const hasSanitizedSvgEnvelope = (content) => {
  const withoutDeclaration = String(content || '')
    .trim()
    .replace(/^<\?xml[^>]*>\s*/i, '');
  return /^<svg(?:\s|>)/i.test(withoutDeclaration);
};

/**
 * Every Result text and every document piece is sanitized here, and only here.
 * @param {unknown} source
 * @param {SvgSanitizer | undefined} sanitizer
 */
const sanitizeText = (source, sanitizer) => sanitizeSvgContent(source, sanitizer);

/**
 * The sanitized start of a wrapped fragment, learned once per sanitizer, so a
 * test's fake sanitizer never lends its prefix to DOMPurify.
 * @type {WeakMap<SvgSanitizer, string>}
 */
const wrapPrefixes = new WeakMap();

/** @param {SvgSanitizer | undefined} sanitizer */
const wrapPrefix = (sanitizer) => {
  if (!sanitizer) throw new Error('SVG sanitization is unavailable.');
  let prefix = wrapPrefixes.get(sanitizer);
  if (prefix === undefined) {
    prefix = withoutSuffix(sanitizeText(wrapSvgFragment(''), sanitizer), '</svg>');
    wrapPrefixes.set(sanitizer, prefix);
  }
  return prefix;
};

/**
 * @param {string} fragment Whole SVG elements.
 * @param {SvgSanitizer | undefined} sanitizer
 */
const sanitizeFragment = (fragment, sanitizer) => {
  const sanitized = unwrapSvgFragment(sanitizeText(wrapSvgFragment(fragment), sanitizer), wrapPrefix(sanitizer));
  if (sanitized === null) throw invalidResult();
  return sanitized;
};

/**
 * @param {string} text
 * @param {string} suffix
 */
const withoutSuffix = (text, suffix) => {
  if (!text.endsWith(suffix)) throw invalidResult();
  return text.slice(0, text.length - suffix.length);
};

/**
 * Sanitize a Generate document piece by piece: the root start tag, each start
 * tag and raw piece, and each children text once per revision; a revision the
 * candidate holds keeps its sanitized text. Joined in order, the pieces are the
 * sanitization of the whole document for the pieces Python writes (gbdraw/web/CLAUDE.md,
 * Runtime data flow).
 *
 * The reuse (CW-06): scope, the committed Results of the shown drawing; input,
 * the children text (its revision) and the sanitizer, and also the page:
 * DOMPurify's SANITIZE_DOM drops an `id` or `name` value that names a property
 * of `document`, and the page's `embed`, `form`, `iframe`, `img` and `object`
 * elements add such names. A held text is the sanitization against the page of
 * the Generate that first admitted it. The app page has none of those named
 * elements, so the page part does not change while the page lives (pinned by
 * the stage S browser case); lifetime, the Result that keeps the text.
 *
 * The Result holds its text once: each segment's sanitized text is a slice of
 * the joined `content` (the engine shares a slice's characters with the text it
 * comes from), never a second copy beside it, and a segment held from an
 * earlier Result is sliced again from this one, so it keeps no other Result's
 * text alive (OV-3737). Once the Result stops holding that text (editor
 * operations replace it at admission; a write replaces it and its runtime lets
 * go of it), the segments get texts of their own (`ownSegmentTexts`).
 * @param {Readonly<DecodedSvgDocument>} document
 * @param {ReadonlyMap<string, Readonly<HeldSegment>>} held
 * @param {SvgSanitizer | undefined} sanitizer
 * @param {SvgAdmissionSite} site
 * @returns {{ content: string, segments: Map<string, Readonly<HeldSegment>> }}
 */
const sanitizeDocumentPieces = (document, held, sanitizer, { phase, resultIndex }) => {
  /** @type {Map<string, Readonly<HeldSegment>>} */
  const sanitizedSegments = new Map();
  /** @type {Map<string, number>} Where each revision's text starts in the joined content. */
  const starts = new Map();
  /** @type {string[]} */
  const parts = [];
  let length = 0;
  /** @param {string} text */
  const append = (text) => {
    parts.push(text);
    length += text.length;
  };
  append(withoutSuffix(sanitizeText(`${document.head}</svg>`, sanitizer), '</svg>'));
  let sanitizedPieces = 0;
  let memoHits = 0;
  for (const piece of document.pieces) {
    if (piece.kind === 'raw') {
      append(sanitizeFragment(piece.text, sanitizer));
      continue;
    }
    append(withoutSuffix(sanitizeFragment(`${piece.start}</g>`, sanitizer), '</g>'));
    let segment = sanitizedSegments.get(piece.revision) ?? held.get(piece.revision);
    if (segment) {
      memoHits += 1;
    } else {
      if (typeof piece.children !== 'string') throw invalidResult();
      segment = Object.freeze({
        revision: piece.revision,
        bytes: piece.bytes,
        sanitized: sanitizeFragment(piece.children, sanitizer)
      });
      sanitizedPieces += 1;
    }
    sanitizedSegments.set(piece.revision, segment);
    if (!starts.has(piece.revision)) starts.set(piece.revision, length);
    append(segment.sanitized);
    append('</g>');
  }
  append('</svg>');
  recordStructuralMetric('svgSanitizedPieceCount', sanitizedPieces, { phase, resultIndex });
  recordStructuralMetric('svgMemoHitCount', memoHits, { phase, resultIndex });
  const content = parts.join('');
  /** @type {Map<string, Readonly<HeldSegment>>} */
  const segments = new Map();
  sanitizedSegments.forEach(({ revision, bytes, sanitized }) => {
    const start = /** @type {number} */ (starts.get(revision));
    segments.set(revision, Object.freeze({ revision, bytes, sanitized: content.slice(start, start + sanitized.length) }));
  });
  return { content, segments };
};

/**
 * Sanitize one Result: a current Worker document piece by piece, any other
 * Result (a saved Session, a legacy import, a test) as its whole `content`.
 * @param {SvgResultCandidate} result
 * @param {SvgSanitizer | undefined} sanitizer
 * @param {SvgAdmissionSite} site
 * @returns {{ content: string, segments: Map<string, Readonly<HeldSegment>> | null }}
 */
const sanitizeAdmittedSvg = (result, sanitizer, site) => {
  const { phase, resultIndex } = site;
  /** @type {Readonly<DecodedSvgDocument> | undefined} */
  const document = phase === SVG_RESULT_SOURCE_CLASSES.CURRENT_WORKER ? result.document : undefined;
  const admitted = document
    ? sanitizeDocumentPieces(document, result[SEGMENTS] ?? new Map(), sanitizer, site)
    : { content: sanitizeText(result.content, sanitizer), segments: null };
  recordSessionLifecycleEvent('result-svg-characters', {
    phase,
    resultIndex,
    value: document ? admitted.content.length : String(result.content || '').length
  });
  recordStructuralMetric('svgSanitizationCount', 1, { phase, resultIndex });
  return admitted;
};

/**
 * The Result a sanitized candidate commits as: its members without the decoded
 * document, the sanitized `content`, and under `SEGMENTS` the sanitized
 * segment of each revision of its document (none for a whole-text Result).
 * @param {SvgResultCandidate} result
 * @param {{ content: string, segments: Map<string, Readonly<HeldSegment>> | null }} admitted
 * @returns {SvgResultEntry}
 */
const admittedResult = (result, { content, segments }) => {
  const { document: _document, [SEGMENTS]: _held, ...rest } = result;
  return segments ? { ...rest, content, [SEGMENTS]: segments } : { ...rest, content };
};

/**
 * @param {Element} svg
 * @param {SvgAdmissionSite} site
 */
const serializeAdmittedSvg = (svg, { phase, resultIndex }) => {
  const content = serializeCleanSvg(svg);
  recordStructuralMetric('svgSerializationCount', 1, { phase, resultIndex });
  return content;
};

// The feature types of the request that drew the Results (its
// `diagramOptions.selectedFeaturesSet`), or null when it names none. The
// Features list reads them from the displayed Result's metadata (R13).
/** @param {readonly string[] | null | undefined} selectedFeatureTypes */
const resultFeatureTypes = (selectedFeatureTypes) => (
  Array.isArray(selectedFeatureTypes) ? Object.freeze(selectedFeatureTypes.map(String)) : null
);

// `legendRowFacts`: Python's Legend row facts of the Result (the rows it drew and the
// keys no row draws), kept in memory with the committed Result; null for a Result Load admitted.
/**
 * @param {FeatureCatalogAdmission} catalogAdmission @param {number} resultIndex @param {string} sourceClass
 * @param {readonly string[] | null} selectedFeatureTypes
 * @param {readonly SvgLegendRowFacts[] | null | undefined} [legendRows]
 * @returns {CommittedSvgResultMetadata}
 */
const metadataFromCatalogAdmission = (catalogAdmission, resultIndex, sourceClass, selectedFeatureTypes, legendRows = null) => {
  const renderedFeatureIdentities = catalogAdmission.renderedIdentitiesByResult[resultIndex];
  if (!renderedFeatureIdentities) {
    throw new Error('The admitted feature catalog is missing Result identity metadata.');
  }
  return Object.freeze({
    renderedFeatureIdentities, sourceClass, selectedFeatureTypes, legendRowFacts: legendRows?.[resultIndex] ?? null
  });
};

/**
 * Whether the Result was admitted: only `markCommitted` writes its runtime state.
 * @param {SvgResultCandidate | null | undefined} result
 * @returns {result is SvgResultEntry}
 */
export const isCommittedSvgResult = (result) => Boolean(committedState(result));

/** @param {SvgResultEntry | null | undefined} result */
export const isCommittedSvgResultMounted = (result) => Boolean(
  committedState(result)?.mounted
);

/** @param {SvgResultEntry} result */
export const getCommittedSvgContent = (result) => {
  const runtime = committedState(result);
  if (!runtime) return null;
  return runtime.mounted ? runtime.mountedContent : result.content;
};

/** @param {SvgResultEntry | null | undefined} result */
export const getCommittedSvgResultMetadata = (result) => (
  committedState(result)?.metadata || null
);

// Whether Legend key `key` is stale for the committed Results `results` (the drawing's):
// none of them reports it (`legendKeyReported`). A Result without facts (admitted at
// Load) reports nothing for certain, so with one among them no key is stale.
/**
 * @param {readonly SvgResultEntry[]} results
 * @param {string} key
 * @returns {boolean}
 */
export const isStaleLegendKey = (results, key) => {
  /** @type {SvgLegendRowFacts[]} */
  const facts = [];
  for (const result of results) {
    const metadata = getCommittedSvgResultMetadata(result);
    if (!metadata || !metadata.legendRowFacts) return false;
    facts.push(metadata.legendRowFacts);
  }
  return facts.length > 0 && !legendKeyReported(facts, key);
};

/** @param {SvgResultEntry | null | undefined} result */
export const getCommittedSvgResultRuntimeIdentity = (result) => (
  committedState(result)?.identity ?? null
);

/**
 * The key of a Result's runtime state, which every content version of the
 * Result shares: its runtime state once committed, else the entry itself. A
 * per-Result record keyed by it lives as long as the Result is referenced.
 * @param {SvgResultEntry} result
 * @returns {object}
 */
export const getCommittedSvgResultRuntimeKey = (result) => committedState(result) ?? result;

const SEGMENT_TEXT_ENCODER = new TextEncoder();
const SEGMENT_TEXT_DECODER = new TextDecoder('utf-8', { ignoreBOM: true });

/**
 * Gives the segments of Result `result` texts of their own in place of slices
 * of the text they were admitted with, for a Result that no longer holds that
 * text: every entry that shares the segments (a History step's too) lets go
 * of it. The segments are the Map this module made at admission, behind any
 * Vue proxy of the Result.
 *
 * A text of its own is decoded from the segment's UTF-8 bytes: a decode makes
 * a new string from bytes on every engine, with no link to the text the slice
 * came from. A copy of the string itself need not be one: `structuredClone`
 * of a string returns the same slice on Node 26.13.1, which kept the whole
 * admitted text alive. The text was decoded from UTF-8 (the reply's bytes),
 * so it is well-formed and the round trip gives it back; `ignoreBOM` keeps a
 * leading U+FEFF.
 * @param {SvgResultEntry} result
 * @returns {SvgResultEntry} `result`
 */
const ownSegmentTexts = (result) => {
  const held = result[SEGMENTS];
  if (!held) return result;
  const segments = /** @type {Map<string, Readonly<HeldSegment>>} */ (toRaw(held));
  segments.forEach((segment, revision) => {
    const sanitized = SEGMENT_TEXT_DECODER.decode(SEGMENT_TEXT_ENCODER.encode(segment.sanitized));
    segments.set(revision, Object.freeze({ ...segment, sanitized }));
  });
  return result;
};

/**
 * Duplicate (OV-3732): the copy of a drawing shows copies of its source's
 * Results, each a Result of its own (its own identity and line, not mounted)
 * with the same text and admission facts, so that showing, mounting or
 * recording one drawing's Result never changes the other's. A Result that was
 * not admitted is copied as it is.
 * @param {readonly SvgResultEntry[]} results
 * @returns {SvgResultEntry[]}
 */
export const admitResultCopies = (results) => results.map((result) => {
  const runtime = committedState(result);
  // A copy outlives its source: once the source's text is not the one its
  // runtime holds, the segments it shares stop slicing that text.
  if (runtime && runtime.mountedContent !== result.content) ownSegmentTexts(result);
  // Its source was admitted with its catalog facts, which the copy shares.
  return runtime ? commitCatalogBackedResult({ ...result }, runtime.metadata) : { ...result };
});

/** @param {SvgResultEntry | null | undefined} result The identity of the first Result of its line, or null. */
export const getCommittedSvgResultLineage = (result) => (
  committedState(result)?.lineage ?? null
);

/**
 * Records whether the preview of Result `result` is mounted; from now on its
 * runtime holds the Result's text. When it held another text (the one an R1
 * write replaced, which the segments slice), the segments get texts of their
 * own first, so that text is let go once History lets go of it too.
 * @param {SvgResultEntry} result
 * @param {boolean} mounted
 */
const markCommittedSvgResult = (result, mounted) => {
  const runtime = committedState(result);
  if (!runtime) return false;
  if (runtime.mountedContent !== result.content) ownSegmentTexts(result);
  runtime.mounted = mounted;
  runtime.mountedContent = result.content;
  return true;
};

/** @param {SvgResultEntry} result */
export const markCommittedSvgResultMounted = (result) => markCommittedSvgResult(result, true);

/** @param {SvgResultEntry} result */
export const markCommittedSvgResultUnmounted = (result) => markCommittedSvgResult(result, false);

/**
 * @param {SvgMutationPlan} plan
 * @param {number} resultIndex
 * @returns {SvgMutationOperations | null}
 */
const currentResultOperations = (plan, resultIndex) => (
  plan.operationsByResult[resultIndex] || null
);

/** @param {SvgMutationOperations | null | undefined} operations */
const hasOperations = (operations) => Boolean(
  operations
  && (
    operations.featureFills.length
    || operations.featureStrokes.length
    || operations.featureVisibility.length
    || operations.labelText.length
    || operations.labelVisibility.length
    || operations.legendFills.length
    || operations.legendStrokes.length
    || operations.legendRenames.length
    || operations.legendDeletes.length
    || operations.legendAdds.length
    || operations.legendOrder.length
    || operations.callerTransforms.length
  )
);

/**
 * @param {SvgMutationOperations | null | undefined} operations
 * @returns {operations is SvgMutationOperations}
 */
const hasDetachedOperations = (operations) => Boolean(
  operations
  && (
    operations.featureFills.length
    || operations.featureStrokes.length
    || operations.featureVisibility.length
    || operations.legendFills.length
    || operations.legendStrokes.length
    || operations.legendRenames.length
    || operations.legendDeletes.length
    || operations.legendAdds.length
    || operations.legendOrder.length
    || operations.callerTransforms.length
  )
);

/**
 * @param {SvgMutationPlan | undefined} plan
 * @param {number} resultCount
 * @returns {SvgMutationPlan}
 */
const requireCurrentMutationPlan = (plan, resultCount) => {
  if (
    !plan
    || (plan.kind !== 'EMPTY' && plan.kind !== 'MUTATING')
    || !Array.isArray(plan.operationsByResult)
    || plan.operationsByResult.length !== resultCount
  ) {
    throw new Error('Current SVG Result admission requires a valid mutation plan.');
  }
  const mutating = plan.operationsByResult.some(hasOperations);
  if ((plan.kind === 'MUTATING') !== mutating) {
    throw new Error('Current SVG Result mutation plan classification is inconsistent.');
  }
  return plan;
};

const freezeEmptyOperations = () => Object.freeze({
  featureFills: Object.freeze([]),
  featureStrokes: Object.freeze([]),
  featureVisibility: Object.freeze([]),
  labelText: Object.freeze([]),
  labelVisibility: Object.freeze([]),
  legendFills: Object.freeze([]),
  legendStrokes: Object.freeze([]),
  legendRenames: Object.freeze([]),
  legendDeletes: Object.freeze([]),
  legendAdds: Object.freeze([]),
  legendOrder: Object.freeze([]),
  callerTransforms: Object.freeze([])
});

/**
 * @param {number} resultCount
 * @returns {SvgMutationPlan}
 */
export const createEmptySvgMutationPlan = (resultCount) => {
  if (!Number.isSafeInteger(resultCount) || resultCount < 0) {
    throw new TypeError('An EMPTY SVG mutation plan requires a nonnegative Result count.');
  }
  return Object.freeze({
    kind: 'EMPTY',
    operationsByResult: Object.freeze(
      Array.from({ length: resultCount }, () => freezeEmptyOperations())
    )
  });
};

/**
 * @param {Element} element
 * @param {string} name
 * @param {unknown} value
 */
const setAttributeIfDifferent = (element, name, value) => {
  const normalized = String(value);
  if (element.getAttribute(name) === normalized) return false;
  element.setAttribute(name, normalized);
  return true;
};

/**
 * @param {Element} element
 * @param {string} name
 */
const removeAttributeIfPresent = (element, name) => {
  if (!element.hasAttribute(name)) return false;
  element.removeAttribute(name);
  return true;
};

// An operation that keeps what the Result shows (a live value not known yet)
// still claims the attribute, so a reconcile leaves it as it is.
/**
 * @param {{ painted: Map<Element, Set<string>> }} index
 * @param {Element} element
 * @param {string} name
 */
const keepPaintAttribute = (index, element, name) => {
  index.painted.set(element, (index.painted.get(element) || new Set()).add(name));
};

// Two values the executor writes as one: a color in any spelling of it, as
// the picker cannot give Python's spelling back (OV-4038); any other value, a
// stroke width included, as written. Python never receives a stroke edit: it
// draws its block stroke width (such as "2.0") and the executor writes the
// edit's width in the edit's spelling, live and after Generate.
/** @param {string} name @param {string} left @param {string} right */
const sameWrittenValue = (name, left, right) => (name === 'fill' || name === 'stroke' ? samePaint(left, right) : left === right);
// A value as the executor writes it: a color in the spelling Python writes for
// it, one a browser draws (`browserColorSpelling`), so a live edit draws
// at once what Generate draws; any other value as written.
/** @param {string} name @param {string} value */
const writtenValue = (name, value) => (name === 'fill' || name === 'stroke' ? browserColorSpelling(value) : value);

// Two values of one attribute that draw the same: a color in any spelling of
// it (`samePaint`), a stroke width as a number ("2" and Python's "2.0"), any
// other attribute (a Legend key, `display`) as written. Load reads with it
// whether a saved element shows Python's value or the edit.
/** @param {string} name @param {unknown} left @param {unknown} right */
const sameAttributeValue = (name, left, right) => {
  const a = text(left);
  const b = text(right);
  if (name === 'stroke-width' && a && b) return Number(a) === Number(b);
  return sameWrittenValue(name, a, b);
};

// A paint attribute the executor changes keeps Python's value beside it
// (`resultBaseAttribute`), recorded on the first change. A value back at the
// recorded one (`sameWrittenValue`) writes Python's spelling (`writtenValue`:
// a Result an older gbdraw drew may hold a color only CairoSVG reads as
// written) and drops the record, so an element at Python's value is as Python
// drew it; any
// other value the executor writes as the element's changes nothing. The index notes
// each attribute an operation sets, so a reconcile leaves it alone, and
// whether the pass changed the Result.
/**
 * @param {{ painted: Map<Element, Set<string>>, changed: boolean }} index
 * @param {Element} element
 * @param {string} name
 * @param {string | number | null} value null removes the attribute.
 */
const setPaintAttribute = (index, element, name, value) => {
  keepPaintAttribute(index, element, name);
  const base = resultBaseAttribute(name);
  const recorded = element.getAttribute(base);
  const current = element.getAttribute(name);
  const requested = value === null ? null : writtenValue(name, String(value));
  // '' records that Python drew no attribute.
  const back = recorded !== null && (recorded === '' || requested === null
    ? (recorded || null) === requested
    : sameWrittenValue(name, recorded, requested));
  const next = back ? (recorded ? writtenValue(name, recorded) : null) : requested;
  if (!back && (current === null || next === null ? current === next : sameWrittenValue(name, current, next))) return false;
  if (back) element.removeAttribute(base);
  else if (recorded === null) element.setAttribute(base, current ?? '');
  if (next === null) element.removeAttribute(name);
  else element.setAttribute(name, next);
  index.changed = true;
  return true;
};

// The domains a reconcile returns to Python's values, and the attributes
// each one owns on feature elements, on Legend swatches, and on Legend rows
// (a rename's key and a delete's hiding). A Legend row stroke also strokes
// the row's features.
const PAINT_DOMAIN_ATTRIBUTES = Object.freeze({
  featureFills: { feature: ['fill'], swatch: [], row: [] },
  featureStrokes: { feature: ['stroke', 'stroke-width'], swatch: [], row: [] },
  featureVisibility: { feature: ['display'], swatch: [], row: [] },
  legendFills: { feature: [], swatch: ['fill'], row: [] },
  legendStrokes: { feature: ['stroke', 'stroke-width'], swatch: ['stroke', 'stroke-width'], row: [] },
  legendRenames: { feature: [], swatch: [], row: ['data-legend-key'] },
  legendDeletes: { feature: [], swatch: [], row: ['display'] }
});
const RESULT_PAINT_DOMAINS = Object.freeze(
  /** @type {Array<keyof typeof PAINT_DOMAIN_ATTRIBUTES>} */ (Object.keys(PAINT_DOMAIN_ATTRIBUTES))
);

/** @param {Element} element @returns {'feature' | 'swatch' | 'row'} */
const paintElementKind = (element) => {
  if (element.hasAttribute('data-legend-key')) return 'row';
  for (let node = element.parentElement; node; node = node.parentElement) {
    if (node.hasAttribute('data-legend-key')) return 'swatch';
  }
  return 'feature';
};

// THE writer of the names a Result's Legend draws (D-09, PD-OI-042 scenario
// revision 2): after the Legend operations of a pass, each shown row's text is
// the naming rule's answer (legend-row-names.js) for the rows the Legend shows,
// by their names and the swatches they show. No operation writes a row's text;
// Python's own texts are this rule's answer for the rows it drew. Rows of one
// name and one swatch are one row (D-28): the later of them is hidden under
// `LEGEND_MERGED_ROW`, which holds the key of the earlier row (D-35,
// `legendRowKeys`), and shows again on the pass that finds its name or
// swatch different (a delete or a retirement of a merged row first shows it,
// `unmergeLegendRow`). Returns whether a text or a merge changed.
/** @param {Parameters<typeof namedLegends>[0]} svg */
const nameLegendRows = (svg) => {
  let changed = false;
  const displayRecord = resultBaseAttribute('display');
  namedLegends(svg).forEach((legend) => {
    const all = Array.from(legend.querySelectorAll('g[data-legend-key]'));
    const merged = new Map(all.filter((row) => row.hasAttribute(LEGEND_MERGED_ROW))
      .map((row) => [row, row.getAttribute(LEGEND_MERGED_ROW)]));
    merged.forEach((_, row) => {
      row.removeAttribute(LEGEND_MERGED_ROW);
      if (!row.hasAttribute(displayRecord)) row.removeAttribute('display');
    });
    /** @type {Map<string, string>} A name and swatch, and the key of the row that draws them. */
    const seen = new Map();
    const rows = all.filter(legendRowShown).filter((row) => {
      const identity = JSON.stringify([legendRowName(row), legendRowSwatch(row)]);
      const into = seen.get(identity);
      if (into === undefined) return Boolean(seen.set(identity, pythonLegendKey(row)));
      row.setAttribute('display', 'none');
      row.setAttribute(LEGEND_MERGED_ROW, into);
      if (merged.get(row) !== into) changed = true;
      merged.delete(row);
      return false;
    });
    if (merged.size > 0) changed = true;
    const drawn = drawnLegendNames(rows.map((row) => ({ name: legendRowName(row), swatch: legendRowSwatch(row) })));
    rows.forEach((row, at) => {
      const label = row.querySelector('text');
      if (!label || drawnLegendRowName(row) === drawn[at]) return;
      writeDrawnLegendRowName(label, drawn[at]);
      changed = true;
    });
  });
  return changed;
};

// A row the naming pass merged shows again, so an operation that hides it
// hides a shown row (D-28).
/** @param {Element} row */
const unmergeLegendRow = (row) => {
  if (!row.hasAttribute(LEGEND_MERGED_ROW)) return;
  row.removeAttribute(LEGEND_MERGED_ROW);
  row.removeAttribute('display');
};

// An added row's key and name: `data-legend-name` only where the name is not
// the key, as Python writes it (a rule's row, whose name is the rule's caption).
/** @param {Element} row @param {string} key @param {string | undefined} name */
const setAddedRowIdentity = (row, key, name) => {
  row.setAttribute('data-legend-key', key);
  if (name && name !== key) row.setAttribute('data-legend-name', name);
  else row.removeAttribute('data-legend-name');
};

/**
 * Return every attribute the executor changed in `domains` and no operation
 * of this pass set to the value Python drew (a Legend row's key; its text
 * follows in `nameLegendRows`). Returns whether an attribute returned, and whether a Legend row did.
 * @param {Element} root
 * @param {readonly string[]} domains
 * @param {Map<Element, Set<string>>} painted
 * @returns {{ changed: boolean, rowsChanged: boolean }}
 */
const restorePaintBases = (root, domains, painted) => {
  const owned = { feature: new Set(), swatch: new Set(), row: new Set() };
  domains.forEach((domain) => {
    const attributes = PAINT_DOMAIN_ATTRIBUTES[/** @type {keyof typeof PAINT_DOMAIN_ATTRIBUTES} */ (domain)];
    attributes?.feature.forEach((name) => owned.feature.add(name));
    attributes?.swatch.forEach((name) => owned.swatch.add(name));
    attributes?.row.forEach((name) => owned.row.add(name));
  });
  let changed = false;
  let rowsChanged = false;
  if (owned.feature.size === 0 && owned.swatch.size === 0 && owned.row.size === 0) return { changed, rowsChanged };
  [root, ...Array.from(root.querySelectorAll(RESULT_BASE_SELECTOR))].forEach((element) => {
    const kind = paintElementKind(element);
    owned[kind].forEach((name) => {
      if (painted.get(element)?.has(name)) return;
      const base = resultBaseAttribute(name);
      const value = element.getAttribute(base);
      if (value === null) return;
      if (value === '') element.removeAttribute(name);
      else element.setAttribute(name, value);
      element.removeAttribute(base);
      changed = true;
      if (kind === 'row') rowsChanged = true;
    });
  });
  return { changed, rowsChanged };
};

/**
 * The lookups one admission or reconcile builds from the Result on first use,
 * and what the operations paint.
 * @typedef {object} LazyMutationIndex
 * @property {Map<Element, Set<string>>} painted The attributes an operation set, by element.
 * @property {boolean} changed Whether a paint attribute changed.
 * @property {() => Map<string, Element[]>} features The elements of each rendered Feature.
 * @property {() => { entries: Map<string, Element[]>, groups: Element[] }} legends The Legend rows by key, and the feature Legend groups.
 * @property {SvgResultRoot} svg The Result.
 */

/**
 * @param {SvgResultRoot} svg
 * @param {SvgAdmissionSite} site
 * @returns {LazyMutationIndex}
 */
const createLazyMutationIndex = (svg, { phase, resultIndex }) => {
  /** @type {{ featureElements: Map<string, Element[]> | null, legendEntries: Map<string, Element[]> | null, legendGroups: Element[] | null }} */
  const built = {
    featureElements: null,
    legendEntries: null,
    legendGroups: null
  };
  let announced = false;
  const announce = () => {
    if (announced) return;
    announced = true;
    recordStructuralMetric('svgMutationIndexBuildCount', 1, { phase, resultIndex });
  };
  return {
    /** @type {Map<Element, Set<string>>} */
    painted: new Map(),
    changed: false,
    svg,
    features() {
      announce();
      if (built.featureElements) return built.featureElements;
      const featureElements = new Map();
      built.featureElements = featureElements;
      Array.from(svg.querySelectorAll(FEATURE_SELECTOR)).forEach((element) => {
        const renderedId = getFeatureIdentity(element);
        if (!renderedId) return;
        if (!featureElements.has(renderedId)) featureElements.set(renderedId, []);
        // `get` holds the array set on the line above.
        /** @type {Element[]} */ (featureElements.get(renderedId)).push(element);
      });
      recordStructuralMetric('featureDomFullScanCount', 1, { phase, resultIndex });
      return built.featureElements;
    },
    legends() {
      announce();
      if (built.legendEntries) return {
        entries: built.legendEntries,
        // `legendGroups` is set together with `legendEntries` below.
        groups: /** @type {Element[]} */ (built.legendGroups)
      };
      const rowsByKey = new Map();
      built.legendEntries = rowsByKey;
      built.legendGroups = getAllFeatureLegendGroups(svg);
      // A row is found by its key (`pythonLegendKey`): Python's, also once
      // renamed or hidden, or an editor row's own, unless a row of Python's has it.
      built.legendGroups.forEach((group) => {
        /** @type {Map<PythonLegendKey, Element>} */
        const seen = new Map();
        const rows = Array.from(group.querySelectorAll('g[data-legend-key]'));
        [...rows.filter((entry) => !isEditorRow(entry)), ...rows.filter(isEditorRow)].forEach((entry) => {
          const caption = pythonLegendKey(entry);
          const other = seen.get(caption);
          if (other && !isEditorRow(other) && isEditorRow(entry)) return;
          if (!caption || other) {
            throw new Error('Current SVG contains an ambiguous Legend binding.');
          }
          seen.set(caption, entry);
          if (!rowsByKey.has(caption)) rowsByKey.set(caption, []);
          // `get` holds the array set on the line above.
          /** @type {Element[]} */ (rowsByKey.get(caption)).push(entry);
        });
      });
      recordStructuralMetric('legendDomFullScanCount', 1, { phase, resultIndex });
      return { entries: built.legendEntries, groups: built.legendGroups };
    }
  };
};

/** @param {Element} entry */
const isEditorRow = (entry) => entry.getAttribute('data-legend-owner') === 'direct-editor';

/**
 * @param {LazyMutationIndex} index
 * @param {string} renderedId
 */
const requireFeatureElements = (index, renderedId) => {
  const elements = index.features().get(renderedId) || [];
  if (elements.length === 0) {
    throw new Error('Sanitized SVG content is missing a rendered Feature binding.');
  }
  return elements;
};

// A stroke edit of a feature, its own or its Legend row's, strokes the
// elements that show the feature's stroke (`featureStrokeElements`); `keep`
// keeps what they show of the attributes it sets (a Legend row whose
// features are not known yet).
/**
 * @param {LazyMutationIndex} index
 * @param {FeatureStrokeEdit} stroke
 * @param {boolean} [keep]
 */
const strokeFeature = (index, { renderedId, strokeColor, strokeWidth }, keep = false) => {
  /** @type {(element: Element, name: string, value: string | number) => unknown} */
  const paint = keep ? (element, name) => keepPaintAttribute(index, element, name) : (element, name, value) => setPaintAttribute(index, element, name, value);
  featureStrokeElements(requireFeatureElements(index, renderedId)).forEach((element) => {
    if (strokeColor) paint(element, 'stroke', strokeColor);
    if (strokeWidth !== null) paint(element, 'stroke-width', strokeWidth);
  });
};

/**
 * @param {LazyMutationIndex} index
 * @param {string} caption
 * @param {{ allowMissing?: boolean }} [options]
 * @param {(caption: string) => boolean} [mayBeAbsent]
 */
const requireLegendEntries = (index, caption, { allowMissing = false } = {}, mayBeAbsent = () => false) => {
  const entries = index.legends().entries.get(caption) || [];
  if (entries.length === 0 && !allowMissing && !mayBeAbsent(caption)) throw invalidResult();
  return entries;
};

/**
 * @param {LazyMutationIndex} index
 * @param {Pick<SvgMutationOperations, 'featureFills' | 'featureStrokes' | 'featureVisibility'>} operations
 */
const applyFeatureOperations = (index, operations) => {
  operations.featureFills.forEach(({ renderedId, color }) => {
    const targets = filterFeatureFillTargets(requireFeatureElements(index, renderedId));
    if (targets.length === 0) {
      throw new Error('Sanitized SVG content is missing a rendered Feature fill target.');
    }
    targets.forEach((element) => (color === null
      ? keepPaintAttribute(index, element, 'fill')
      : setPaintAttribute(index, element, 'fill', color)));
  });
  operations.featureStrokes.forEach((stroke) => strokeFeature(index, stroke));
  operations.featureVisibility.forEach(({ renderedId, mode }) => {
    requireFeatureElements(index, renderedId).forEach((element) => {
      setPaintAttribute(index, element, 'display', mode === 'off' ? 'none' : null);
    });
  });
};

// The rows a rename of `from` names (`apply_legend_row_edits`, V-OD26): the rows of its key; else, while the
// Result has no row of that key, the "other" row of `from` read as a feature type, unless a rename (`renames`)
// names that row. A key that is no feature type's has no "other" row in a Result.
/**
 * @param {LazyMutationIndex} index @param {{ from: string, allowMissing?: boolean }} rename
 * @param {readonly { from?: unknown }[]} renames @param {((caption: string) => boolean) | undefined} mayBeAbsent
 * @returns {Element[]}
 */
const renamedLegendRows = (index, { from, allowMissing }, renames, mayBeAbsent) => {
  const { entries } = index.legends();
  const other = otherFeatureRowKey(from);
  const otherRows = entries.has(/** @type {PythonLegendKey} */ (from)) || renames.some((rename) => rename.from === other)
    ? [] : entries.get(other) || [];
  return otherRows.length > 0 ? otherRows : requireLegendEntries(index, from, { allowMissing }, mayBeAbsent);
};

// `mayBeAbsent(caption)` says whether Python's Legend row facts let a required row
// be missing from this Result (OV-63). Fills, strokes, renames, and deletes
// address a row of Python's by Python's key; an addition and its styles address
// the editor row by its caption; the order addresses the keys the rows show.
// Returns whether a Legend row was added, renamed, hidden, or moved.
/**
 * @param {LazyMutationIndex} index
 * @param {Pick<SvgMutationOperations, 'legendFills' | 'legendStrokes' | 'legendRenames' | 'legendDeletes' | 'legendAdds' | 'legendOrder'>} operations
 * @param {{ displayed?: boolean, mayBeAbsent?: (caption: string) => boolean }} [options]
 */
const applyLegendOperations = (index, operations, {
  displayed = false, mayBeAbsent = /** @type {((caption: string) => boolean) | undefined} */ (undefined)
} = {}) => {
  /** @param {SvgMutationOperations['legendFills'][number] | LegendStrokeOperation} operation A fill, a stroke, or the like: each names its row by `caption`. */
  const requireRow = (operation) => requireLegendEntries(index, operation.caption, operation, mayBeAbsent);
  let changed = false;
  // Python never draws a row the Legend editor added, so the row is added first and
  // a fill or stroke on it then finds it like a generated row (OV-86). An added row
  // copies Python's first row as Python drew it, before this pass styles that row,
  // whatever row a user order shows first (OV-2188).
  // A rule commit's row (`ifAbsent`) is added only where the Result lacks it,
  // before the row it replaces, and owned by the rules; a row of that caption
  // the Result has stays as it is, shown again if a commit retired it.
  // An editor row goes before the rows of the later additions, as Generate
  // appends them in order, so a renamed editor row keeps its place among them.
  operations.legendAdds.forEach(({ caption, name, color, xPos, yPos, ifAbsent = false, before = '' }, addIndex) => {
    const { entries, groups } = index.legends();
    const existingEntries = entries.get(caption) || [];
    if (ifAbsent && existingEntries.length > 0) {
      existingEntries.forEach((entry) => {
        if (!entry.hasAttribute(resultBaseAttribute('display'))) changed = removeAttributeIfPresent(entry, 'display') || changed;
      });
      return;
    }
    if (existingEntries.length > 0) {
      existingEntries.forEach((entry) => {
        const swatch = legendSwatch(entry);
        if (!swatch) throw new Error('Current SVG has no Legend swatch template.');
        // The editor row's own color is its drawn fill; Python drew none.
        const recolored = setAttributeIfDifferent(swatch, 'fill', writtenValue('fill', color));
        const unrecorded = removeAttributeIfPresent(swatch, resultBaseAttribute('fill'));
        setAddedRowIdentity(entry, caption, name);
        if (setAttributeIfDifferent(entry, 'data-legend-owner', 'direct-editor') || recolored || unrecorded) index.changed = true;
        changed = moveLegendEntryToAnchor(entry, xPos, yPos) || changed;
      });
      return;
    }
    if (groups.length === 0) {
      throw new Error('Current SVG cannot admit the requested Legend addition.');
    }
    entries.set(caption, groups.map((group) => {
      const rows = Array.from(group.querySelectorAll('g[data-legend-key]'));
      // The template is Python's first row, whatever row a user order shows
      // first (OV-2188): its own row when it has one, since a rule commit's row
      // an older build saved may carry a copied GC row's "no line".
      const pythonRows = pythonOrderedLegendRows(group);
      const template = pythonRows.find((pythonRow) => !pythonRow.hasAttribute('data-legend-owner')) ?? pythonRows[0];
      const row = /** @type {Element | null} */ (template?.cloneNode(true) || null);
      if (!row) throw new Error('Current SVG has no Legend entry template.');
      // The copy is of Python's row as drawn, not of that row's edits (OV-121);
      // Python draws no hidden row.
      restorePaintBases(row, RESULT_PAINT_DOMAINS, new Map());
      row.removeAttribute('display');
      setAddedRowIdentity(row, caption, name);
      const swatch = legendSwatch(row);
      if (!swatch) throw new Error('Current SVG has no Legend swatch template.');
      swatch.setAttribute('fill', writtenValue('fill', color));
      row.setAttribute('data-legend-owner', ifAbsent ? SPECIFIC_COLOR_FILE_OWNER : 'direct-editor');
      moveLegendEntryToAnchor(row, xPos, yPos);
      const later = new Set(operations.legendAdds.slice(addIndex + 1).map((add) => add.caption));
      const next = rows.find((entry) => (before
        ? pythonLegendKey(entry) === before
        : !ifAbsent && isEditorRow(entry) && later.has(pythonLegendKey(entry))));
      if (next?.parentElement) next.parentElement.insertBefore(row, next);
      else group.appendChild(row);
      return row;
    }));
    changed = true;
  });
  operations.legendFills.forEach((operation) => {
    const { color } = operation;
    requireRow(operation).forEach((entry) => {
      const swatch = legendSwatch(entry);
      if (!swatch) throw new Error('Sanitized SVG content is missing a Legend swatch.');
      setPaintAttribute(index, swatch, 'fill', color);
    });
  });
  // Read after this pass added its rows, as the feature popup reads the displayed Result.
  applyLegendStrokes(index, operations.legendStrokes, requireRow);
  // A rename keeps the row in place and Python's key as a record; the Legend
  // layout then places every row in the Legend's order, as Python does (OV-156).
  operations.legendRenames.forEach(({ from, to, allowMissing }) => {
    renamedLegendRows(index, { from, allowMissing }, operations.legendRenames, mayBeAbsent).forEach((entry) => {
      changed = setPaintAttribute(index, entry, 'data-legend-key', to) || changed;
    });
  });
  // A delete hides the row and keeps it with Python's key, so a reconcile
  // without the delete shows it in its place.
  // A rule commit's retired row (`retire`) stays hidden, with no record, until
  // Python draws the Legend again.
  operations.legendDeletes.forEach(({ caption, allowMissing, retire = false }) => {
    requireLegendEntries(index, caption, { allowMissing }).forEach((entry) => {
      unmergeLegendRow(entry);
      changed = (retire ? setAttributeIfDifferent(entry, 'display', 'none') : setPaintAttribute(index, entry, 'display', 'none'))
        || changed;
    });
  });
  // The edited Legend order is replayed last, over the renderer's slots (D-08).
  // A displayed batch Result that already follows it keeps its order, so the
  // entries only that Result draws keep their places (B18).
  operations.legendOrder.forEach(({ captions }) => {
    index.legends().groups.forEach((group) => { changed = orderLegendGroup(group, captions, displayed) || changed; });
  });
  return changed;
};

// The Legend row strokes of one pass, in the compile's order: every row is
// found first, then each feature takes once the stroke its rows give it
// (`legendRowsFeatureStrokes`), then each row's swatch takes the row's stroke.
/**
 * @param {LazyMutationIndex} index
 * @param {readonly LegendStrokeOperation[]} strokes
 * @param {(operation: LegendStrokeOperation) => Element[]} requireRow
 */
const applyLegendStrokes = (index, strokes, requireRow) => {
  const strokeRows = legendStrokeRowsOf(index, strokes.length > 0);
  const strokedRows = strokes.map((operation) => /** @type {const} */ ([operation, requireRow(operation)]));
  const { reached, pending } = legendRowsFeatureStrokes(strokedRows.map(([{ caption, strokeColor, strokeWidth, reach }]) => ({
    reach, stroke: { strokeColor, strokeWidth }, rowKey: strokeRows.rowKey(caption), featureRows: strokeRows.featureRows(reach)
  })));
  reached.forEach((stroke) => strokeFeature(index, stroke));
  pending.forEach((stroke) => strokeFeature(index, stroke, true));
  strokedRows.forEach(([{ strokeColor, strokeWidth }, rows]) => rows.forEach((entry) => {
    const swatch = legendSwatch(entry);
    if (!swatch) throw new Error('Sanitized SVG content is missing a Legend swatch.');
    if (strokeColor) setPaintAttribute(index, swatch, 'stroke', strokeColor);
    if (strokeWidth !== null) setPaintAttribute(index, swatch, 'stroke-width', strokeWidth);
  }));
};

// What the Legend row strokes of one pass read of the Result: its rows
// (`pythonLegendRows`), read once when the pass strokes a row, after the pass
// added its rows, as the feature popup reads the displayed Result's.
// `rowKey`: the key a stroke on a row reaches features by, where the Result
// shows the row (`legendStrokeRowKey`). `featureRows`: the row keys of the
// features the Result draws, for each reach (`LegendStrokeReach.featureRows`):
// one keying per reach (the compile gives the strokes of one Result one
// reach), every drawn feature with the key the reach gives it, undefined (not
// known) for one it does not name.
/**
 * @param {LazyMutationIndex} index
 * @param {boolean} strokes Whether the pass strokes a Legend row; without one, no row is read.
 * @returns {{ rowKey: (key: PythonLegendKey) => PythonLegendKey | null, featureRows: (reach: LegendStrokeReach) => FeatureRowKeys }}
 */
const legendStrokeRowsOf = (index, strokes) => {
  /** @type {ReadonlyMap<PythonLegendKey, PythonLegendRow>} */
  const pythonRows = strokes ? pythonLegendRows(index.svg) : new Map();
  /** @type {Map<LegendStrokeReach['featureRows'], FeatureRowKeys>} */
  const keyed = new Map();
  return {
    rowKey: (key) => legendStrokeRowKey(pythonRows, key),
    featureRows: ({ featureRows }) => {
      const known = keyed.get(featureRows);
      if (known) return known;
      const keys = new Map(featureRows(pythonRows));
      const rows = [...index.features().keys()].map((id) => /** @type {const} */ ([/** @type {RenderedFeatureId} */ (id), keys.get(/** @type {RenderedFeatureId} */ (id))]));
      keyed.set(featureRows, rows);
      return rows;
    }
  };
};

// The executor's one ordering of a feature Legend group (R3). The first change
// of a group's order records Python's order of its rows (their Python keys).
/** @param {Element} group @param {readonly string[]} captions @param {boolean} keepFollowed */
const orderLegendGroup = (group, captions, keepFollowed) => {
  const pythonOrder = JSON.stringify(pythonOrderedLegendRows(group).map(pythonLegendKey));
  const moved = orderLegendEntries(group, captions, { keepFollowed });
  if (moved && !group.hasAttribute(LEGEND_ORDER_RECORD)) group.setAttribute(LEGEND_ORDER_RECORD, pythonOrder);
  return moved;
};

// The Legend structure a reconcile shows returns to Python's where no
// operation keeps it: editor rows no addition names are removed, and a group
// whose order no order operation sets takes Python's recorded order again.
// Returns whether a row was removed or moved.
/**
 * @param {{ legends: () => { groups: Element[] } }} index
 * @param {SvgMutationOperations} operations
 * @param {readonly string[]} domains
 */
const restoreLegendStructure = (index, operations, domains) => {
  let changed = false;
  const { groups } = index.legends();
  if (domains.includes('legendAdds')) {
    const added = new Set(operations.legendAdds.map(({ caption }) => caption));
    groups.forEach((group) => Array.from(group.querySelectorAll('g[data-legend-key]')).forEach((entry) => {
      if (!isEditorRow(entry) || added.has(pythonLegendKey(entry))) return;
      entry.remove();
      changed = true;
    }));
  }
  if (domains.includes('legendOrder') && operations.legendOrder.length === 0) {
    groups.forEach((group) => {
      if (!group.hasAttribute(LEGEND_ORDER_RECORD)) return;
      const order = recordedGroupOrder(group);
      if (order) changed = orderLegendGroup(group, order.map(text), false) || changed;
      // The record's removal is a change, so the stored Result loses it too.
      group.removeAttribute(LEGEND_ORDER_RECORD);
      changed = true;
    });
  }
  return changed;
};

/**
 * Reconcile one Result's mounted SVG with its compiled editor operations,
 * using the executor that Generate admission uses (D-07, PD-OI-062). Every
 * operation given is applied; then each attribute the executor changed
 * earlier in one of `domains` that no operation set returns to the value
 * Python drew, and the Legend structure of `domains` returns to Python's where
 * no operation keeps it: a row's key and text (`legendRenames`), a hidden row
 * (`legendDeletes`), the editor rows (`legendAdds`), and the order
 * (`legendOrder`). A second call changes nothing.
 * The preview binder owns label DOM identity, so label operations stay with
 * it. Legend operations are diagram-wide and a batch Result shows only its own
 * categories and features, so an absent caption or feature is skipped.
 * Returns whether the reconcile changed the Result, so a caller commits only
 * a change (OV-345), and whether the Legend's rows changed, so the caller
 * lays it out once.
 * @param {SvgResultRoot} svg
 * @param {SvgMutationOperations} operations
 * @param {{ resultIndex?: number, domains?: readonly string[] }} [options]
 * @returns {{ changed: boolean, legendChanged: boolean }}
 */
export const reconcileMountedResult = (svg, operations, { resultIndex = 0, domains = RESULT_PAINT_DOMAINS } = {}) => {
  const index = createLazyMutationIndex(svg, { phase: 'result-selection', resultIndex });
  const present = (/** @type {Readonly<Record<string, unknown>>} */ operation) => (
    index.features().get(String(operation.renderedId)) || []
  ).length > 0;
  applyFeatureOperations(index, {
    featureFills: operations.featureFills.filter(present),
    featureStrokes: operations.featureStrokes.filter(present),
    featureVisibility: operations.featureVisibility.filter(present)
  });
  let legendChanged = false;
  if (index.legends().groups.length > 0) {
    // Every row operation addresses Python's key (the index keeps it for a
    // renamed row), or an editor row's own key, and may miss its row here.
    /**
     * @template {Readonly<Record<string, unknown>>} T
     * @param {T} operation
     */
    const allowMissing = (operation) => ({ ...operation, allowMissing: true });
    legendChanged = applyLegendOperations(index, {
      legendFills: operations.legendFills.map(allowMissing),
      legendStrokes: operations.legendStrokes.map(allowMissing),
      legendRenames: operations.legendRenames.map(allowMissing),
      legendDeletes: operations.legendDeletes.map(allowMissing),
      legendAdds: operations.legendAdds,
      legendOrder: operations.legendOrder
    }, { displayed: true });
    legendChanged = restoreLegendStructure(index, operations, domains) || legendChanged;
  }
  const restored = restorePaintBases(svg, domains, index.painted);
  const named = nameLegendRows(svg);
  return {
    changed: index.changed || legendChanged || restored.changed || named,
    legendChanged: restored.rowsChanged || legendChanged || named
  };
};

/**
 * A saved feature color edit: a color, or a color with the Legend caption it
 * names (older Sessions wrote the color alone).
 * @typedef {string | { color?: unknown, caption?: unknown } | null} SavedFeatureColorEdit
 */
/**
 * A saved stroke edit of a feature or a Legend row.
 * @typedef {{ strokeColor?: unknown, strokeWidth?: unknown }} SavedStrokeEdit
 */
/**
 * A saved Legend row as Load reads it: its caption, Python's key, and the
 * features older Sessions listed.
 * @typedef {{ caption?: unknown, originalCaption?: unknown, featureIds?: unknown }} SavedLegendEntry
 */
/**
 * The stroke and color edits a saved Result shows, as Load reads them for its
 * mode, and the values the Session recorded as Python's.
 * @typedef {object} SavedResultEdits
 * @property {Record<string, unknown>} featureColorOverrides Unvalidated: each a `SavedFeatureColorEdit` or anything else.
 * @property {Record<string, SavedStrokeEdit>} featureStrokeOverrides
 * @property {SavedLegendEntry[]} legendEntries
 * @property {boolean} listedOrderEdited Whether the saved listed rows stand in an order of the user's own against
 *   the saved inventory (`isLegendOrderEdited`): the record of a Session that holds no `orderEdited`.
 * @property {Record<string, string>} legendColorOverrides
 * @property {Record<string, SavedStrokeEdit>} legendStrokeOverrides
 * @property {Record<string, string>} originalLegendColors
 * @property {string[]} originalLegendOrder The captions of the rows Python drew (the Legend inventory).
 * @property {readonly Partial<SpecificColorRule>[]} rules The color rules the mode's drawing loads, read as saved rules.
 * @property {FeatureTypeColors} palette The drawing's type colors, in which its Results' rule rows are keyed.
 * @property {ReadonlyMap<PythonLegendKey, PythonLegendKey>} [legendRekeys] The rule rows whose key that reading
 *   changes (`savedRuleRowRekeys`, F2), old key to new; the other fields are already under the new keys.
 * @property {'circular' | 'linear'} mode
 * @property {boolean} resultsRecordPythonPaint The Session's Results carry records of Python's paint
 *   (`SourceFacts`, read from the file's own version: a Session 27-44 Python converted saved none).
 * @property {Readonly<Record<string, LabelSourceRow>>} [featureOverrides]
 *   The drawing's saved feature rows, whose label source texts the Results record (OV-3848,
 *   `createSavedResultPlan`'s `labelSources`).
 */

// Python strokes the feature parts of one kind alike within one size class
// (a Circular record; a whole Linear canvas): a block and its outline with
// the block stroke, a block drawn under an outline (one that does not show
// the feature's stroke, `featureStrokeElements`) with none, a connector with
// the line stroke. A Legend swatch of a feature row has the block stroke
// of the first record. Returns each part of one feature with its kind.
/**
 * @param {readonly Element[]} parts
 * @param {boolean} perRecord
 * @returns {Array<[Element, string]>}
 */
const strokeKinds = (parts, perRecord) => {
  const shown = new Set(featureStrokeElements(parts));
  return parts.map((element) => {
    const record = perRecord ? text(element.getAttribute('data-gbdraw-record-index')) : '';
    if (getFeaturePart(element) === FEATURE_PART_CONNECTOR) return [element, `${record}|connector`];
    return [element, `${record}|${shown.has(element) ? 'block' : 'outlined'}`];
  });
};

// Python's stroke of each kind of feature part (`strokeKinds`): the one every
// part of that kind shows that no saved stroke edit reached; null where those
// parts disagree. Load records a stroke edit's base by it
// (`recordSavedEditBases`).
/**
 * @param {LazyMutationIndex} index
 * @param {ReadonlySet<string>} edited The rendered features a saved stroke edit reached.
 * @param {boolean} perRecord
 * @returns {Map<string, { color: unknown, width: unknown } | null>}
 */
const pythonStrokesByKind = (index, edited, perRecord) => {
  /** @type {Map<string, { color: unknown, width: unknown } | null>} */
  const drawnStrokes = new Map();
  index.features().forEach((parts, renderedId) => {
    if (edited.has(renderedId)) return;
    strokeKinds(parts, perRecord).filter(([element]) => !isAutoFeatureUnderlay(element)).forEach(([element, kind]) => {
      const drawn = { color: element.getAttribute('stroke'), width: element.getAttribute('stroke-width') };
      const known = drawnStrokes.get(kind);
      if (known === undefined) drawnStrokes.set(kind, drawn);
      else if (known && !(sameAttributeValue('stroke', known.color, drawn.color) && sameAttributeValue('stroke-width', known.width, drawn.width))) {
        drawnStrokes.set(kind, null);
      }
    });
  });
  return drawnStrokes;
};
// Python's stroke of a feature part of `kind` (`pythonStrokesByKind`); an Auto underlay's is its own.
/**
 * @param {Element} element
 * @param {string} kind
 * @param {Map<string, { color: unknown, width: unknown } | null>} drawnStrokes
 */
const pythonStrokeOf = (element, kind, drawnStrokes) => (
  isAutoFeatureUnderlay(element) ? AUTO_FEATURE_UNDERLAY_STROKE : drawnStrokes.get(kind)
);

// Sessions older than 46 (main writes 44) saved a Result with its stroke and
// color edits drawn in but without the records of Python's values. Load
// records them once, on each element that shows its edit, so Reset and Undo
// return it to Python's value: fills from the catalog, swatch fills from the
// Legend's original colors, and strokes from the parts of the same kind that
// no saved stroke edit reached (a stroke an edit or the Session kept may be an
// edited one, or another Result's). A kind no part of which escaped the
// edits, or whose parts disagree, is not known: its parts get no record and
// show the saved stroke until Generate. Returns whether it recorded a value.
/**
 * @param {SvgResultRoot} svg
 * @param {{ resultIndex: number, catalogAdmission: FeatureCatalogAdmission, edits: SavedResultEdits }} saved
 * @returns {boolean}
 */
const recordSavedEditBases = (svg, { resultIndex, catalogAdmission, edits }) => {
  const index = createLazyMutationIndex(svg, { phase: 'session-load', resultIndex });
  let recorded = false;
  /** @param {Element} element @param {string} name @param {unknown} edited @param {unknown} original */
  const record = (element, name, edited, original) => {
    const current = element.getAttribute(name);
    if (edited === null || edited === undefined || edited === '') return;
    // A catalog row without Python's fill cannot say what Python drew: no record.
    if (name === 'fill' && !text(original)) return;
    // A value read from the drawing returns as written; one the Session kept
    // as a number is as good as any spelling of it.
    const drawn = typeof original === 'number' ? sameAttributeValue(name, current, original) : text(current) === text(original);
    if (drawn || !sameAttributeValue(name, current, edited) || element.hasAttribute(resultBaseAttribute(name))) return;
    element.setAttribute(resultBaseAttribute(name), text(original));
    recorded = true;
  };
  /**
   * @param {string} key
   * @returns {RenderedFeatureId[]}
   */
  const renderedIdsOf = (key) => overrideKeyTargets(catalogAdmission, key)
    .filter((target) => target.resultIndex === resultIndex).map((target) => /** @type {RenderedFeatureId} */ (target.renderedId));
  const elementsOf = (/** @type {string} */ renderedId) => index.features().get(renderedId) || [];

  /** @type {Map<string, RenderedFeatureId[]>} */
  const namedIdsByCaption = new Map();
  /** @type {Map<string, LegendRowFeature>} */
  const renderedFeatures = catalogAdmission.renderedFeaturesByResult?.[resultIndex] || new Map();
  Object.entries(edits.featureColorOverrides).forEach(([key, edit]) => {
    // The cast: an object (the test), whose fields are unchecked.
    const fields = edit && typeof edit === 'object' ? /** @type {{ color?: unknown, caption?: unknown }} */ (edit) : null;
    const color = text(fields ? fields.color : edit);
    const caption = text(fields ? fields.caption : '');
    renderedIdsOf(key).forEach((renderedId) => {
      if (caption) namedIdsByCaption.set(caption, [...(namedIdsByCaption.get(caption) || []), /** @type {RenderedFeatureId} */ (renderedId)]);
      filterFeatureFillTargets(elementsOf(renderedId)).forEach((element) => (
        record(element, 'fill', color, renderedFeatures.get(renderedId)?.fill_color)
      ));
    });
  });
  /** @type {Array<[RenderedFeatureId, SavedStrokeEdit]>} The rendered features each stroke edit reaches. */
  const stroked = [];
  Object.entries(edits.featureStrokeOverrides).forEach(([key, edit]) => {
    if (setsFeatureStroke(edit)) renderedIdsOf(key).forEach((renderedId) => stroked.push([renderedId, edit]));
  });
  const ownStrokes = ownStrokeFieldsOf(stroked);
  const rows = index.legends().entries;
  // A swatch shows its Legend color; its record keeps Python's. Both stores
  // are keyed by the row's key.
  Object.entries(edits.legendColorOverrides).forEach(([key, color]) => {
    // A row key is data: only an own entry is a saved color (OV-982).
    const original = ownEntry(edits.originalLegendColors, key);
    if (original === undefined) return;
    (rows.get(key) || []).forEach((row) => {
      const swatch = legendSwatch(row);
      if (swatch) record(swatch, 'fill', color, original);
    });
  });
  // The saved row strokes by row key: own entries only (OV-982).
  const rowStrokeEdits = new Map(Object.entries(edits.legendStrokeOverrides));
  /** @type {Array<[string, SavedStrokeEdit]>} The stroked rows, in the compile's order (`styledLegendCaptions`). */
  const strokedRows = [...styledLegendCaptions(Object.keys(edits.legendColorOverrides), [...rowStrokeEdits.keys()])]
    .flatMap((key) => {
      const edit = rowStrokeEdits.get(key);
      return setsFeatureStroke(edit) ? [/** @type {[string, SavedStrokeEdit]} */ ([key, edit])] : [];
    });
  // A row's stroke reaches the features in the row, and those that may be in
  // it while their rule matches are not known (at a Load, none is): a record
  // is written only where an element shows the edit, so the first compile with
  // known matches returns the others to Python's stroke.
  const featureRows = strokedRows.length > 0 ? savedFeatureRows(svg, edits, renderedFeatures) : [];
  const { reached: rowReached, pending: rowPending } = legendRowsFeatureStrokes(strokedRows.map(([key, edit]) => {
    const entry = edits.legendEntries.find((row) => legendEntryKey(row) === key);
    /** @type {LegendRowReach} */
    const reach = {
      listedIds: /** @type {RenderedFeatureId[]} */ ((Array.isArray(entry?.featureIds) ? entry.featureIds : []).map(text).filter(Boolean)),
      namedIds: namedIdsByCaption.get(key) || [],
      ownStrokes
    };
    const rowKey = (rows.get(key) || []).length > 0 ? /** @type {PythonLegendKey} */ (key) : null;
    return { reach, stroke: savedRowStroke(edit), rowKey, featureRows };
  }));
  [...rowReached, ...rowPending].forEach(({ renderedId, ...shown }) => stroked.push([renderedId, shown]));

  const perRecord = edits.mode === 'circular';
  const drawnStrokes = pythonStrokesByKind(index, new Set(stroked.map(([renderedId]) => renderedId)), perRecord);
  const firstPart = [...index.features().values()].flat().find((element) => !isAutoFeatureUnderlay(element));
  const firstBlocks = `${perRecord ? text(firstPart?.getAttribute('data-gbdraw-record-index')) : ''}|block`;
  /** @param {Element} element @param {{ color: unknown, width: unknown } | null | undefined} drawn @param {SavedStrokeEdit} edit */
  const recordStroke = (element, drawn, edit) => {
    if (!drawn) return;
    record(element, 'stroke', edit.strokeColor, drawn.color);
    record(element, 'stroke-width', edit.strokeWidth, drawn.width);
  };
  stroked.forEach(([renderedId, edit]) => {
    strokeKinds(elementsOf(renderedId), perRecord).forEach(([element, kind]) => recordStroke(
      element, pythonStrokeOf(element, kind, drawnStrokes), edit
    ));
  });

  strokedRows.forEach(([caption, edit]) => {
    (rows.get(caption) || []).forEach((row) => {
      const swatch = legendSwatch(row);
      if (swatch) recordStroke(swatch, drawnStrokes.get(firstBlocks), edit);
    });
  });
  return recorded;
};

// The row key of each feature a loaded Result draws (`drawnFeatureRowKeys`),
// by the saved rules and Python's rows of the Result, its rule rows keyed in
// the drawing's type colors (a rule of the type color value draws its type's).
/**
 * @param {SvgResultRoot} svg
 * @param {Pick<SavedResultEdits, 'rules' | 'originalLegendOrder' | 'palette'>} edits
 * @param {ReadonlyMap<string, LegendRowFeature>} renderedFeatures The Result's catalog features, by rendered id.
 * @returns {FeatureRowKeys}
 */
const savedFeatureRows = (svg, { rules, originalLegendOrder, palette }, renderedFeatures) => {
  const [context] = resultLegendRowContexts({ rules, originalLegendOrder },
    { renderedFeaturesByResult: [renderedFeatures], palette, pythonRowsByResult: [pythonLegendRows(svg)] });
  const rowKeys = drawnFeatureRowKeys(context);
  return [...renderedFeatures].map(([renderedId, feature]) => /** @type {const} */ ([/** @type {RenderedFeatureId} */ (renderedId), rowKeys.keyOf(feature)]));
};

// The renamed generated rows a Session lists, by their caption: main's writer
// (Sessions 44 to 46) renamed a row of Python's by rewriting its key and kept
// Python's caption only as the entry's `originalCaption`. Only a caption no
// other listed entry has, that is not itself a generated caption (Python may
// draw a row of it), names one such row.
/** @param {SavedResultEdits} edits @returns {Map<string, string>} */
const savedLegendRenames = (edits) => {
  const generated = new Set(edits.originalLegendOrder.map(text));
  /** @type {Map<string, number>} */
  const listed = new Map();
  edits.legendEntries.forEach((entry) => listed.set(text(entry?.caption), (listed.get(text(entry?.caption)) || 0) + 1));
  return new Map(edits.legendEntries.flatMap((entry) => {
    const caption = text(entry?.caption);
    const original = text(entry?.originalCaption);
    return caption && original && caption !== original && generated.has(original) && !generated.has(caption)
      && listed.get(caption) === 1 ? [[caption, original]] : [];
  }));
};

// A Result saved before the executor recorded Python's Legend key shows such
// a rename without the record, so a live edit addressed by Python's key misses
// the row. Load records it once, on the one row of Python's with the renamed
// caption, in a Result that has no row of Python's caption (U3a H1).
// Returns whether it recorded a key.
/** @param {SvgResultRoot} svg @param {Map<string, string>} renames @returns {boolean} */
const recordSavedLegendKeys = (svg, renames) => {
  let recorded = false;
  const keyRecord = resultBaseAttribute('data-legend-key');
  const groups = getAllFeatureLegendGroups(svg);
  const rows = groups.flatMap((group) => Array.from(group.querySelectorAll('g[data-legend-key]')));
  const drawnKeys = new Set(rows.flatMap((row) => [text(row.getAttribute('data-legend-key')), text(row.getAttribute(keyRecord))]));
  groups.forEach((group) => {
    const groupRows = Array.from(group.querySelectorAll('g[data-legend-key]'));
    renames.forEach((original, caption) => {
      if (drawnKeys.has(original)) return;
      const named = groupRows.filter((row) => text(row.getAttribute('data-legend-key')) === caption);
      const [row] = named;
      if (named.length === 1 && !row.hasAttribute('data-legend-owner') && !row.hasAttribute(keyRecord)) {
        row.setAttribute(keyRecord, original);
        recorded = true;
      }
    });
  });
  return recorded;
};

// F2: a rule row whose key the reading of the saved captions changes (a
// caption saved with its own color ID whose rule is the only rule of that
// caption) shows its old key in the saved figure. Load moves the row to its
// new key, as it moves the edits stored under it (`rekeyLegendRecords`), and
// draws the names. A rename's record of the old key moves with it. Returns
// whether it moved a row.
/** @param {SvgResultRoot} svg @param {ReadonlyMap<PythonLegendKey, PythonLegendKey>} rekeyed @returns {boolean} */
const rekeySavedRuleRows = (svg, rekeyed) => {
  const lookup = /** @type {ReadonlyMap<string, string>} */ (rekeyed);
  let moved = false;
  getAllFeatureLegendGroups(svg).flatMap((group) => Array.from(group.querySelectorAll('g[data-legend-key]'))).forEach((row) => {
    ['data-legend-key', resultBaseAttribute('data-legend-key')].forEach((attribute) => {
      const to = lookup.get(text(row.getAttribute(attribute)));
      if (to === undefined) return;
      row.setAttribute(attribute, to);
      moved = true;
    });
  });
  return moved && (nameLegendRows(svg), true);
};

// D-19: a build of first-parent main (fe6861f0 to this naming rule) drew a
// color rule's row under its key, `Complex IV [#ffe700]` or `tRNA [#ff0000]`,
// as the row's text and wrote no `data-legend-name`. Load names such a row
// once, as Python names it now: the row whose key the key mirror allocates to
// a loaded rule takes that rule's caption as its name, and the naming pass
// draws the names. The key stays, so the edits saved under it stay on the row.
// A row that has a name, or shows a rename, keeps it. The rows are keyed in
// what the Result draws: its Legend state (`resultLegendRowContexts`) of its
// rendered features, the saved type colors, and its own rows. Returns whether
// it named a row.
const SAVED_COLOR_ID = / \[(?:#[0-9a-f]{6}|none)\]/;
/**
 * @param {SvgResultRoot} svg @param {SavedResultEdits} edits
 * @param {ResultRenderedFeatures | undefined} rendered The Result's rendered features (none without a catalog).
 * @returns {boolean}
 */
const nameSavedRuleRows = (svg, edits, rendered) => {
  const [context] = resultLegendRowContexts({ rules: edits.rules, originalLegendOrder: edits.originalLegendOrder },
    { renderedFeaturesByResult: [rendered], palette: edits.palette, pythonRowsByResult: [pythonLegendRows(svg)] });
  /** @type {Map<string, string>} */
  const names = new Map(captionedRuleRows(context).map((row) => [row.key, row.name]));
  const keyRecord = resultBaseAttribute('data-legend-key');
  let named = false;
  namedLegends(svg).flatMap((legend) => Array.from(legend.querySelectorAll('g[data-legend-key]'))).forEach((row) => {
    const key = pythonLegendKey(row);
    const name = names.get(key);
    if (!name || name === key || row.hasAttribute('data-legend-name') || row.hasAttribute(keyRecord)) return;
    row.setAttribute('data-legend-name', name);
    named = true;
  });
  return named && (nameLegendRows(svg), true);
};

/**
 * A legacy normalization of a Result saved without composition metadata (a
 * Session 40 Result of main 8228ffab or 7aad9e3e, OV-273): `applies` tells it
 * from the Result's text.
 * @typedef {{ transform: SvgResultTransform, applies: (content: unknown) => boolean }} LegacyResultNormalization
 */

// A Result an older gbdraw drew may hold a fill or stroke a browser drops: an
// rgb() or rgba() spelling only CairoSVG reads, or a color with a space around
// it that neither CSS nor the sanitizer takes (U+0085), as a Default colors
// file gave it. Both admissions write each such value of the DOM they build,
// after the sanitizer, as the executor writes it (`writtenValue`): a value
// whose browser spelling differs from it without its CSS whitespace. A paint a
// browser draws, or one outside the colors Python writes (`url(#g)`), stays as
// it is, and so do the records of Python's paint (`data-gbdraw-base-fill`), so a
// color set back returns in the spelling Python writes. No Result this gbdraw
// writes holds one.
/** @param {string} value */
const undrawnPaint = (value) => {
  const read = cssTrim(value);
  return browserColorSpelling(read) !== read;
};
// A stored attribute value as the DOM of its sanitized text holds it, a model
// of how the sanitizer reads an attribute: an older sanitizer stored a
// no-break space as `&nbsp;` (`htmlWrittenAsXml`); DOMPurify's HTML parser
// decodes the references (`decodeAttributeText`), trims each attribute value
// with JavaScript's trim (U+00A0, U+3000 and U+FEFF too) and writes the
// document as HTML, which writes a tab, line feed or carriage return it decoded
// from a character reference (`&#10;`) as the character; the XML parse reads
// each as a space (tests/web/svg-result-load-paints.playwright.spec.js compares
// it with DOMPurify).
/** @param {string} text */
export const sanitizedAttributeValue = (text) => decodeAttributeText(htmlWrittenAsXml(text)).trim().replace(/\r\n?|[\t\n]/g, ' ');
const STORED_PAINT = /(?<![\w:-])(?:fill|stroke)="([^"]*)"/gi;
/**
 * Whether the Result's text holds a paint its admitted DOM holds in a spelling
 * a browser drops: each distinct stored fill and stroke value, read once.
 * @param {unknown} content
 */
const holdsUndrawnPaint = (content) => {
  const written = new Set(Array.from(String(content ?? '').matchAll(STORED_PAINT), ([, value]) => value));
  return [...written].some((value) => undrawnPaint(sanitizedAttributeValue(value)));
};
// The similarity-group highlight of gbdraw 0.12.0 to 0.14.5 wrote a blue
// stroke onto the group's feature paths and the value each showed before it
// in `data-og-original-<attribute>` ('': none), so a Session saved while a
// group was highlighted holds both in its Result text (OV-4840). Load puts the
// recorded value back where the path still shows the highlight's (a stroke
// edit made before the highlight, also where Python drew the highlight's own
// value) and drops the highlight's record. A record of Python's stroke
// (`resultBaseAttribute`) in the highlight's value is the highlight's where an
// edit made during it recorded it, and Python's own where Python drew that
// value: `recordHighlightedPythonStrokes` alone corrects it.
const SAVED_HIGHLIGHT_RECORD = 'data-og-original-';
/** @type {Readonly<Record<'stroke' | 'stroke-width', string>>} */
const SAVED_HIGHLIGHT_VALUES = Object.freeze({ stroke: '#2563eb', 'stroke-width': '2.4' });
const SAVED_HIGHLIGHT_NAMES = /** @type {('stroke' | 'stroke-width')[]} */ (Object.keys(SAVED_HIGHLIGHT_VALUES));
// Whether a Result's text may hold a highlight's stroke: its record, or a
// record of Python's stroke in the highlight's value.
/** @param {unknown} content */
const holdsSavedHighlight = (content) => {
  const written = String(content ?? '');
  return written.includes(SAVED_HIGHLIGHT_RECORD) || SAVED_HIGHLIGHT_NAMES.some((name) => (
    written.includes(`${resultBaseAttribute(name)}="${SAVED_HIGHLIGHT_VALUES[name]}"`)
  ));
};
/**
 * The value each stroke attribute showed before the highlight, by element,
 * where a record of Python's stroke holds the highlight's value.
 * @typedef {Map<Element, Partial<Record<'stroke' | 'stroke-width', string>>>} SavedHighlightBefores
 */
/**
 * @param {SvgResultRoot} svg
 * @param {SvgAdmissionSite} site
 * @param {boolean} perRecord Whether Python's strokes differ by record (Circular).
 * @returns {boolean}
 */
const repairSavedHighlightStrokes = (svg, site, perRecord) => {
  const recorded = svg.querySelectorAll(SAVED_HIGHLIGHT_NAMES.map((name) => `[${SAVED_HIGHLIGHT_RECORD}${name}]`).join(', '));
  /** @type {SavedHighlightBefores} */
  const befores = new Map();
  for (const element of recorded) {
    for (const name of SAVED_HIGHLIGHT_NAMES) {
      const before = element.getAttribute(`${SAVED_HIGHLIGHT_RECORD}${name}`);
      if (before === null) continue;
      element.removeAttribute(`${SAVED_HIGHLIGHT_RECORD}${name}`);
      const highlight = SAVED_HIGHLIGHT_VALUES[name];
      const base = element.getAttribute(resultBaseAttribute(name));
      if (sameAttributeValue(name, element.getAttribute(name), highlight)) {
        if (before) element.setAttribute(name, before);
        else element.removeAttribute(name);
      } else if (base !== null && sameAttributeValue(name, base, highlight)) {
        befores.set(element, { ...befores.get(element), [name]: before });
      }
    }
  }
  return recordHighlightedPythonStrokes(svg, site, perRecord, befores) || recorded.length > 0;
};
// A record of Python's stroke in the highlight's value is the highlight's
// where a stroke edit made during the highlight recorded it (Clear may have
// dropped the highlight's record since), and Python's own where Python drew
// that value. Python draws no stroke edit and one stroke for each kind of
// feature part (`pythonStrokesByKind`, read from the parts no record marks as
// edited): where that stroke is known, the record is it, and dropped when the
// edit shows it. Where it is not known, the value the highlight's record kept
// (`befores`) stands in for it; with neither, the record stays, and Reset of
// the edit draws the highlight's stroke until Generate.
/**
 * @param {SvgResultRoot} svg
 * @param {SvgAdmissionSite} site
 * @param {boolean} perRecord
 * @param {SavedHighlightBefores} befores
 * @returns {boolean}
 */
const recordHighlightedPythonStrokes = (svg, site, perRecord, befores) => {
  /** @param {Element} element */
  const highlightBases = (element) => SAVED_HIGHLIGHT_NAMES.filter((name) => (
    sameAttributeValue(name, element.getAttribute(resultBaseAttribute(name)), SAVED_HIGHLIGHT_VALUES[name])
  ));
  const strokeRecords = SAVED_HIGHLIGHT_NAMES.map((name) => `[${resultBaseAttribute(name)}]`).join(', ');
  if (![...svg.querySelectorAll(strokeRecords)].some((element) => highlightBases(element).length > 0)) return false;
  const index = createLazyMutationIndex(svg, site);
  const edited = [...index.features()].filter(([, parts]) => parts.some((element) => (
    SAVED_HIGHLIGHT_NAMES.some((name) => element.hasAttribute(resultBaseAttribute(name)))
  )));
  const drawnStrokes = pythonStrokesByKind(index, new Set(edited.map(([renderedId]) => renderedId)), perRecord);
  let changed = false;
  edited.forEach(([, parts]) => strokeKinds(parts, perRecord).forEach(([element, kind]) => {
    const drawn = pythonStrokeOf(element, kind, drawnStrokes);
    for (const name of highlightBases(element)) {
      const python = drawn ? (name === 'stroke' ? drawn.color : drawn.width) : befores.get(element)?.[name];
      if (python === undefined || sameAttributeValue(name, python, SAVED_HIGHLIGHT_VALUES[name])) continue;
      if (sameAttributeValue(name, element.getAttribute(name), python)) element.removeAttribute(resultBaseAttribute(name));
      else element.setAttribute(resultBaseAttribute(name), text(python));
      changed = true;
    }
  }));
  return changed;
};
/** @param {SvgResultRoot} svg @returns {boolean} */
const respellUndrawnPaints = (svg) => {
  /** @type {Map<string, boolean>} Each distinct value, read once. */
  const undrawn = new Map();
  let changed = false;
  for (const element of svg.querySelectorAll('[fill],[stroke]')) {
    for (const name of ['fill', 'stroke']) {
      const value = element.getAttribute(name);
      if (value === null) continue;
      if (!undrawn.has(value)) undrawn.set(value, undrawnPaint(value));
      if (!undrawn.get(value)) continue;
      element.setAttribute(name, writtenValue(name, value));
      changed = true;
    }
  }
  return changed;
};

/**
 * The plan a current Session's Results are admitted with at Load: none, or,
 * for each Result the legacy normalization applies to, that normalization;
 * for each Result of a Session that saved no records of Python's paint (a
 * Session 27-44, `SourceFacts`), the records of the edits it shows
 * (`recordSavedEditBases`);
 * for each Result the records of Python's key on the rows a Session
 * renamed without one (`recordSavedLegendKeys`); and for each Result whose
 * text shows a color ID while the Session has captioned color rules, the names
 * of its rule rows (`nameSavedRuleRows`); and for each Result that holds a
 * paint its sanitized DOM holds in a spelling a browser drops, that paint as
 * Python writes it (`respellUndrawnPaints`); and for each Result saved while
 * a similarity-group highlight was on, the strokes before it
 * (`repairSavedHighlightStrokes`).
 * @param {readonly { content?: unknown }[]} results
 * @param {FeatureCatalogAdmission} catalogAdmission
 * @param {SavedResultEdits | null} edits
 * @param {LegacyResultNormalization | null} [legacy]
 * @param {ReadonlyMap<number, ReadonlyMap<string, string>>} [labelSources] The source text each saved feature
 *   row records, by Result and rendered feature ID (services/preview-affordances.js labelSourceTextsByResult).
 * @returns {SvgMutationPlan}
 */
export const createSavedResultPlan = (results, catalogAdmission, edits, legacy = null, labelSources = new Map()) => {
  const editsShown = edits && [
    edits.featureColorOverrides, edits.featureStrokeOverrides, edits.legendColorOverrides, edits.legendStrokeOverrides
  ].some((overrides) => Object.keys(overrides || {}).length > 0);
  const needsRecords = Boolean(edits && editsShown && !edits.resultsRecordPythonPaint);
  const normalizes = (/** @type {{ content?: unknown }} */ result) => Boolean(legacy?.applies(result?.content));
  const legacyNormalizationCount = results.filter(normalizes).length;
  const renames = edits ? savedLegendRenames(edits) : new Map();
  const captioned = Boolean(edits?.rules.some((rule) => text(rule.cap)));
  const namesRuleRows = (/** @type {{ content?: unknown }} */ result) => captioned && SAVED_COLOR_ID.test(String(result?.content ?? ''));
  const rekeyed = edits?.legendRekeys ?? new Map();
  // The rows' label source texts (`labelSources`), and a Result an older build
  // saved with the label binder's marks (OV-3848).
  const recordsLabels = (/** @type {{ content?: unknown }} */ result, /** @type {number} */ resultIndex) => (
    labelSources.has(resultIndex) || String(result?.content ?? '').includes(LABEL_EDITABLE_ATTRIBUTE)
  );
  const undrawnPaints = results.map((result) => holdsUndrawnPaint(result?.content));
  const highlighted = results.map((result) => holdsSavedHighlight(result?.content));
  if (legacyNormalizationCount === 0 && renames.size === 0 && !needsRecords && rekeyed.size === 0 && !results.some(namesRuleRows)
    && !results.some(recordsLabels) && !undrawnPaints.includes(true) && !highlighted.includes(true)) {
    return createEmptySvgMutationPlan(results.length);
  }
  const savedEdits = /** @type {SavedResultEdits} */ (edits);
  return Object.freeze({
    kind: 'MUTATING',
    legacyNormalizationCount,
    operationsByResult: Object.freeze(results.map((result, resultIndex) => {
      // The strokes a saved similarity-group highlight wrote are put back
      // before any reader of the saved paint. The records find a row by the
      // key the normalized Legend shows, so the normalization comes first,
      // then the re-key of the rows whose stored
      // edits Load moved; the paint records find a renamed row by the key it
      // shows, so they come before the key records. The names read Python's
      // fills and the renamed rows, so they come after them; the paints a
      // browser cannot read are written in its spelling after every reader
      // of the saved paint.
      const transforms = [
        ...(highlighted[resultIndex]
          ? [(/** @type {SvgResultRoot} */ svg) => repairSavedHighlightStrokes(svg, { phase: 'session-load', resultIndex }, edits?.mode === 'circular')]
          : []),
        ...(legacy && normalizes(result) ? [legacy.transform] : []),
        ...(rekeyed.size > 0 ? [(/** @type {SvgResultRoot} */ svg) => rekeySavedRuleRows(svg, rekeyed)] : []),
        ...(needsRecords
          ? [(/** @type {SvgResultRoot} */ svg) => recordSavedEditBases(svg, { resultIndex, catalogAdmission, edits: savedEdits })]
          : []),
        ...(renames.size > 0 ? [(/** @type {SvgResultRoot} */ svg) => recordSavedLegendKeys(svg, renames)] : []),
        ...(namesRuleRows(result)
          ? [(/** @type {SvgResultRoot} */ svg) => nameSavedRuleRows(svg, savedEdits, catalogAdmission.renderedFeaturesByResult[resultIndex])]
          : []),
        ...(recordsLabels(result, resultIndex)
          ? [(/** @type {SvgResultRoot} */ svg) => recordLabelSourceTexts(svg, labelSources.get(resultIndex) ?? new Map())]
          : []),
        ...(undrawnPaints[resultIndex] ? [respellUndrawnPaints] : [])
      ];
      return transforms.length > 0
        ? Object.freeze({ ...freezeEmptyOperations(), callerTransforms: Object.freeze(transforms) })
        : freezeEmptyOperations();
    }))
  });
};

/**
 * Runs a saved Result's display checks (`SavedResultDisplayChecks`) on its root, after the plan's transforms. It
 * throws for a Result its drawing cannot show. Checks that are missing (an omitted option, read as `undefined`) fail
 * with a TypeError at the first read, and so does a `bindsComposition` that is neither a function nor null, at its
 * call.
 * @param {SvgResultRoot} svg
 * @param {SavedResultDisplayChecks} displayChecks
 * @param {string} sourceClass The source class the display mounts the Result with.
 * @param {SvgAdmissionSite} site
 */
const runDisplayChecks = (svg, { bindsComposition }, sourceClass, site) => {
  // The Result as the display reads it: an index of its rows, read once, as the display's is.
  createLazyMutationIndex(svg, site).legends();
  if (bindsComposition !== null) bindsComposition(svg, sourceClass);
};

/**
 * @param {SvgResultCandidate} result
 * @param {CommittedSvgResultMetadata} metadata
 * @param {SvgMutationOperations | null} operations
 * @param {{ sanitizer?: SvgSanitizer, parser?: typeof DOMParser, resultIndex: number, sourceClass: string, legendRows?: readonly SvgLegendRowFacts[] | null,
 *   replaced: SvgResultEntry | null, displayChecks: SavedResultDisplayChecks | null }} options `displayChecks`: a saved Result's (none for Generate's).
 */
const admitCurrentResult = (
  result,
  metadata,
  operations,
  {
    sanitizer,
    parser,
    resultIndex,
    sourceClass,
    legendRows,
    replaced,
    displayChecks
  }
) => {
  const phase = sourceClass;
  const admitted = admittedResult(result, sanitizeAdmittedSvg(result, sanitizer, { phase, resultIndex }));
  const sanitized = admitted.content;
  if (!hasSanitizedSvgEnvelope(sanitized)) {
    throw new Error('The diagram engine returned malformed SVG content.');
  }
  // Label DOM identity is reconstructed by the one mounted-preview Label binder.
  // Keep its intent in the plan, but do not require transient mounted hooks on a
  // detached Worker SVG before PreviewRuntime has installed the candidate.
  const edited = hasDetachedOperations(operations) ? operations : null;
  if (!edited && displayChecks === null) {
    return commitCatalogBackedResult(admitted, metadata, replaced);
  }

  const svg = parseSanitizedSvg(sanitized, parser);
  recordStructuralMetric('applicationSvgParseCount', 1, { phase, resultIndex });
  let changed = false;
  if (edited) {
    const index = createLazyMutationIndex(svg, { phase, resultIndex });
    applyFeatureOperations(index, edited);
    const rowsChanged = [applyLegendOperations(index, edited, {
      mayBeAbsent: (caption) => legendRowMayBeAbsent(legendRows, resultIndex, caption)
    }), nameLegendRows(svg)].includes(true);
    // Every transform runs; one that returns false changed nothing.
    const transformed = edited.callerTransforms
      .map((transform) => transform(svg, { result: admitted, resultIndex }) !== false).includes(true);
    changed = index.changed || rowsChanged || transformed;
  }
  if (displayChecks !== null) runDisplayChecks(svg, displayChecks, sourceClass, { phase, resultIndex });
  // A Result the plan leaves as it is keeps its bytes (OV-345).
  if (!changed) {
    return commitCatalogBackedResult(admitted, metadata, replaced);
  }
  const content = serializeAdmittedSvg(svg, { phase, resultIndex });
  // The serialized root is the Result's text; nothing else holds the sanitized
  // text the segments slice.
  return commitCatalogBackedResult(ownSegmentTexts({ ...admitted, content }), metadata, replaced);
};

/**
 * @param {SvgResultSource} source
 * @param {SvgMutationPlan | undefined} mutationPlan `requireCurrentMutationPlan` throws when it is missing.
 * @param {SvgAdmissionRuntime & { replacedResults?: readonly SvgResultEntry[] | null, displayChecks: SavedResultDisplayChecks | null }} options
 *   `displayChecks`: a saved Result's (`SavedResultDisplayChecks`); none for a Result Generate drew.
 */
const admitCatalogBackedResults = (
  source,
  mutationPlan,
  {
    sanitizer = globalThis.DOMPurify || globalThis.window?.DOMPurify,
    parser = globalThis.DOMParser || globalThis.window?.DOMParser,
    selectedFeatureTypes = null,
    replacedResults = null,
    displayChecks
  }
) => {
  const { results, catalogAdmission, sourceClass, legendRows } = source;
  requireAlignedCatalogAdmission(catalogAdmission, results);
  const plan = requireCurrentMutationPlan(mutationPlan, results.length);
  const featureTypes = resultFeatureTypes(selectedFeatureTypes);
  recordSessionLifecycleEvent('svg.admission-started', {
    phase: sourceClass,
    resultCount: results.length,
    mutationKind: plan.kind
  });
  recordStructuralMetric('currentLegacyNormalizationCount', plan.legacyNormalizationCount || 0, { phase: sourceClass });
  recordStructuralMetric('legacyOverrideMigrationCount', 0, { phase: sourceClass });
  recordStructuralMetric('manualRuleFeatureMatchCount', 0, { phase: sourceClass });
  const admitted = results.map((result, resultIndex) => admitCurrentResult(
    result,
    // `requireAlignedCatalogAdmission` above throws for a null admission.
    metadataFromCatalogAdmission(/** @type {FeatureCatalogAdmission} */ (catalogAdmission), resultIndex, sourceClass, featureTypes, legendRows),
    currentResultOperations(plan, resultIndex),
    { sanitizer, parser, resultIndex, sourceClass, legendRows, replaced: replacedResults?.[resultIndex] ?? null, displayChecks }
  ));
  recordSessionLifecycleEvent('svg.admission-completed', {
    phase: sourceClass,
    resultCount: admitted.length,
    mutationKind: plan.kind
  });
  recordSessionLifecycleEvent('artifact.candidate-completed', {
    phase: sourceClass,
    resultCount: admitted.length,
    // `requireAlignedCatalogAdmission` above throws for a null admission.
    catalogFootprint: /** @type {FeatureCatalogAdmission} */ (catalogAdmission).scalarMetrics
  });
  return admitted;
};

/**
 * Admit only a freshly decoded current Worker response. The runtime token minted
 * by diagram-generation.js and exact catalog object alignment are both required.
 */
/**
 * @param {any} generationResponse A decoded Worker response.
 * @param {Partial<CurrentGeneratedAdmissionOptions>} [options] Admission throws when the catalog admission or plan is missing.
 */
export const admitCurrentGeneratedResults = (
  generationResponse,
  {
    catalogAdmission,
    mutationPlan,
    sanitizer,
    parser,
    selectedFeatureTypes,
    replacedResults = null
  } = {}
) => {
  if (!isCurrentWorkerGenerationResponse(generationResponse)) {
    throw new Error('Current SVG Results require runtime Worker provenance.');
  }
  if (generationResponse.metadata?.featureCatalog !== catalogAdmission?.catalog) {
    throw new Error('Current Worker SVG Results do not own the admitted feature catalog.');
  }
  const source = createRuntimeSource(
    SVG_RESULT_SOURCE_CLASSES.CURRENT_WORKER,
    requireResultList(generationResponse.results),
    requireAlignedCatalogAdmission(catalogAdmission, generationResponse.results),
    normalizeLegendRowFacts(generationResponse.metadata?.legendRows, generationResponse.results)
  );
  return admitCatalogBackedResults(source, mutationPlan, { sanitizer, parser, selectedFeatureTypes, replacedResults, displayChecks: null });
};

/**
 * @param {SvgResultSource} source
 * @param {CurrentSessionAdmissionOptions} options Admission throws when the plan is missing. `displayChecks` is
 *   required (`null`: none) and is compared with null only, so a Result admitted without it fails with a TypeError at
 *   the first read instead of skipping the checks.
 */
export const admitCurrentSessionResults = (
  source,
  {
    mutationPlan,
    sanitizer,
    parser,
    selectedFeatureTypes,
    displayChecks
  }
) => {
  return admitCatalogBackedResults(
    requireSource(source, SVG_RESULT_SOURCE_CLASSES.CURRENT_SESSION),
    mutationPlan,
    { sanitizer, parser, selectedFeatureTypes, displayChecks }
  );
};

/**
 * @param {SvgResultCandidate} result
 * @param {{ sanitizer?: SvgSanitizer, parser?: typeof DOMParser, transformSvg?: SvgResultTransform | null, sourceClass: string, resultIndex: number,
 *   selectedFeatureTypes: readonly string[] | null, displayChecks: SavedResultDisplayChecks | null }} options
 */
const ingestSvgResult = (
  result,
  {
    sanitizer,
    parser,
    transformSvg,
    sourceClass,
    resultIndex,
    selectedFeatureTypes,
    displayChecks
  }
) => {
  if (isCommittedSvgResult(result)) return result;
  const { content } = sanitizeAdmittedSvg(result, sanitizer, {
    phase: sourceClass,
    resultIndex
  });
  const svg = parseSanitizedSvg(content, parser);
  recordStructuralMetric('applicationSvgParseCount', 1, {
    phase: sourceClass,
    resultIndex
  });
  // A Result without a catalog has no mode: Python's strokes are read record
  // by record, as Circular's may differ, so one record's never stands for another's.
  repairSavedHighlightStrokes(svg, { phase: sourceClass, resultIndex }, true);
  if (typeof transformSvg === 'function') transformSvg(svg, { result, resultIndex });
  respellUndrawnPaints(svg);
  normalizeSvgResultIds(svg);
  // The root as its committed text reads: the display's checks run on what it will mount.
  if (displayChecks !== null) runDisplayChecks(svg, displayChecks, sourceClass, { phase: sourceClass, resultIndex });
  const renderedFeatureIdentities = collectRenderedFeatureIdentitiesFromSvgRoot(svg);
  recordStructuralMetric('svgIdentityScanCount', 1, { phase: sourceClass, resultIndex });
  const serialized = serializeAdmittedSvg(svg, { phase: sourceClass, resultIndex });
  return markCommitted(
    { ...result, content: serialized },
    Object.freeze({ renderedFeatureIdentities, sourceClass, selectedFeatureTypes })
  );
};

/**
 * Admit historical/unclassified persisted SVG through compatibility repair.
 * Current Worker and current-session sources cannot enter this function.
 */
/**
 * @param {SvgResultSource} source
 * @param {LegacyImportAdmissionOptions} options `displayChecks` is required (`null`: none) and is compared with null
 *   only, so a Result admitted without it fails with a TypeError at the first read instead of skipping the checks.
 */
export const admitLegacyImportedResults = (source, options) => {
  const { results, sourceClass } = requireSource(
    source,
    SVG_RESULT_SOURCE_CLASSES.LEGACY_IMPORT
  );
  const {
    sanitizer = globalThis.DOMPurify || globalThis.window?.DOMPurify,
    parser = globalThis.DOMParser || globalThis.window?.DOMParser,
    transformSvg = null,
    selectedFeatureTypes = null,
    displayChecks
  } = options;
  const featureTypes = resultFeatureTypes(selectedFeatureTypes);
  recordSessionLifecycleEvent('svg.admission-started', {
    phase: sourceClass,
    resultCount: results.length
  });
  const admitted = results.map((result, resultIndex) => ingestSvgResult(result, {
    sanitizer,
    parser,
    transformSvg,
    sourceClass,
    resultIndex,
    selectedFeatureTypes: featureTypes,
    displayChecks
  }));
  recordSessionLifecycleEvent('svg.admission-completed', {
    phase: sourceClass,
    resultCount: admitted.length
  });
  return admitted;
};
