// @ts-check
import {
  SOURCE_FEATURE_INDEX_KEYS,
  nonnegativeIntegerAliasStatus,
  overrideKeyTargets
} from './feature-identity.js';
import {
  createOrthogroupFeatureProjection
} from './orthogroup-feature-metadata.js';
import { locationPartBound } from './feature-utils.js';
import { catalogUnitPlaces, catalogUnitRecords } from './linear-units.js';
/** @import { LinearUnitPlace } from './linear-units.js' */
import { toRaw } from '../utils/vue-raw.js';
import {
  recordSessionLifecycleEvent,
  recordStructuralMetric
} from './runtime-test-hooks.js';
import {
  ANCHOR_FEATURE_CATALOG_SCHEMA,
  FEATURE_CATALOG_SCHEMA,
  LEGACY_FEATURE_CATALOG_SCHEMA,
  SEQUENCE_FEATURE_CATALOG_SCHEMA,
  STORED_SEQUENCE_KEYS
} from '../contracts/schema.generated.js';
/** @import { OrthogroupFeatureIndex } from './orthogroup-feature-metadata.js' */
/** @import { RenderedFeatureId } from './legend-svg.js' */
/** @import { RenderedIdentityCollection } from './session-feature-metadata.js' */
/** @import { RenderedTargetAddressing } from './feature-identity.js' */
/** @import { ExtractedFeature, FeatureLabelFields } from './feature-metadata-extraction.js' */

const FEATURE_CATALOG_RELOAD_MESSAGE =
  'The diagram engine returned incompatible feature metadata. Reload the page and Generate again.';

// Schema 4 added source-anchor profiles; schema 5 adds each rendered feature's
// drawn selector values (`drawnSelector`), which live rule matching reads (R4);
// schema 6 stores no sequence: Python reads each one on demand from the request
// the Result was made from (D5, `catalog-sequences.js`).
export { FEATURE_CATALOG_SCHEMA };

// The catalog rows the Python engine writes, one type per kind. Python owns the
// row fields (R7); a row type declares a field with a type only where
// admission checks it (or sets it), and leaves the fields it reads as text
// (`text`) or does not read to the index signature.

/**
 * A biological feature's source-anchor profile (Python's `_source_anchor_profile`), as `validAnchorProfile`
 * checks it.
 * @typedef {object} CatalogAnchorProfile
 * @property {'exact' | 'fuzzy' | 'unavailable'} precision
 * @property {'single' | 'join' | 'order' | 'unknown'} operator
 * @property {'biological' | 'source-forward' | 'ambiguous'} partOrder
 * @property {'+' | '-' | 'unstranded' | 'mixed'} strand
 */

/**
 * The values a rendered feature was drawn with (Python's `_drawn_selector`), as `validDrawnSelector` checks them.
 * @typedef {{ hash: string | null, location: string | null, recordLocation: string | null }} CatalogDrawnSelector
 */

/**
 * A biological feature row (Python's `_normalized_biological_features`): the extracted source feature with its
 * empty values dropped, named by `recordKey` and `biologicalFeatureId` (and `stableFeatureId` when it differs),
 * which admission reads as text. Admission checks its anchor profile and its source feature index
 * (`isCatalogBiologicalRow`); its label fields are text because every writer writes them as text or leaves them
 * out (`FeatureLabelFields`).
 * @typedef {Record<string, unknown> & FeatureLabelFields & {
 *   anchorProfile: CatalogAnchorProfile, sourceFeatureIndex?: number
 * }} CatalogBiologicalFeatureRow
 */

/**
 * A rendered feature row (Python's `_normalized_rendered_features`): its rendered ID `svgId`, its biological
 * feature (`recordKey`, `biologicalFeatureId`) and its `fillColor`, which admission reads as text; the drawn unit
 * of a row of a record drawn in windows (`recordIndex`, `renderedRowUnit`); its drawn selector values, null in a
 * promoted schema 3 or 4 catalog, which admission checks (`isCatalogRenderedRow`).
 * @typedef {Record<string, unknown> & { recordIndex?: number, drawnSelector: CatalogDrawnSelector | null }} CatalogRenderedFeatureRow
 */

/**
 * An orthogroup member (Python's `_normalized_orthogroups`): the biological feature it names (`recordKey`,
 * `biologicalFeatureId`, read as text) and its own fields (`representative`, `role`, `confidence`,
 * `assignmentReason`). The admission's projection adds its feature's fields (`expandOrthogroup`).
 * @typedef {Record<string, unknown>} CatalogOrthogroupMemberRow
 */

/**
 * An orthogroup row (Python's `_normalized_orthogroups`): its `id` and presentation fields (`presentationScope`,
 * `collinearGroupScope`, `groupKind`), read as text, and its members, each an object.
 * @typedef {Record<string, unknown> & { members: CatalogOrthogroupMemberRow[] }} CatalogOrthogroupRow
 */

/**
 * A comparison match row (Python's `_normalized_matches`): its ID, its orthogroup IDs, its presentation fields and
 * the query and subject biological features it names, which admission reads as text and checks against the
 * item's rows.
 * @typedef {Record<string, unknown>} CatalogComparisonMatchRow
 */

/**
 * An annotation row (Python's `_normalized_annotations`); admission checks only that the item's list is a list.
 * @typedef {Record<string, unknown>} CatalogAnnotationRow
 */

/**
 * A catalog or feature row of any kind, for a reader that takes several kinds and reads each field as `unknown`.
 * Held readers still name it (app/run-analysis.js); a reader of one kind takes that kind's type.
 * @typedef {Record<string, unknown>} FeatureCatalogRow
 */

/**
 * A feature row the admission projects for the editors (`extractedFeatures`, `biologicalFeatures`): a biological
 * row with the identity fields admission sets (`expandBiologicalFeature`), and for a rendered feature its rendered
 * row's fields over them. Its label fields are its biological row's: a rendered row holds none (Python's
 * `_normalized_rendered_features` writes none), so the rendered fields laid over them leave them as they are.
 * @typedef {ExtractedFeature & CatalogBiologicalFeatureRow & {
 *   id: string, record_key: string, biological_feature_id: string, stable_override_key: string,
 *   stable_feature_id: string, stable_svg_id: string, svg_id: string
 * }} CatalogFeatureProjection
 */

/**
 * One Result's catalog items.
 * @typedef {object} FeatureCatalogItem
 * @property {number} resultIndex
 * @property {string} resultName
 * @property {string[]} recordKeys The drawn records (units), in drawing order.
 * @property {Record<string, string>} [windowOf] Each unit that is a window of a record, by unit key, to the key of
 *   that record, which the item's rows name (OV-2717); written only when a record is drawn in windows.
 * @property {CatalogBiologicalFeatureRow[]} biologicalFeatures
 * @property {CatalogRenderedFeatureRow[]} features Rendered features, each with `drawnSelector`; a row of a record
 *   drawn in windows names its unit (`recordIndex`).
 * @property {CatalogOrthogroupRow[]} orthogroups
 * @property {CatalogComparisonMatchRow[]} comparisonMatches
 * @property {CatalogAnnotationRow[]} annotations
 */

/**
 * The persisted feature catalog in its current writer format
 * (`FEATURE_CATALOG_SCHEMA`). A reader takes unvalidated data and returns this.
 * @typedef {object} FeatureCatalog
 * @property {number} schema
 * @property {FeatureCatalogItem[]} items
 */

/**
 * A Result as the catalog admission reads it: its name, read as text.
 * @typedef {{ name?: unknown }} FeatureCatalogResult
 */

/**
 * The options of one admission traversal.
 * @typedef {object} FeatureCatalogAdmissionOptions
 * @property {boolean} [adopt] Mark the validated catalog as adopted and keep it by reference.
 * @property {unknown} [mode] The request mode, `circular` or `linear`, read as text.
 */

/**
 * @typedef {object} CatalogScalarMetrics
 * @property {number} resultCount
 * @property {number} itemCount
 * @property {number} recordCount
 * @property {number} renderedFeatureCount
 * @property {number} biologicalFeatureCount
 * @property {number} orthogroupRecordCount
 * @property {number} comparisonMatchCount
 * @property {number} annotationCount
 */

/**
 * The editor projections of one admission, derived from the catalog rows.
 * @typedef {object} FeatureCatalogFeatureState
 * @property {CatalogFeatureProjection[]} extractedFeatures
 * @property {CatalogFeatureProjection[]} biologicalFeatures
 * @property {string[]} featureRecordIds Each drawn record's ID, by drawn record index (`record_idx`).
 * @property {LinearUnitPlace[]} featureRecordPlaces Where each drawn record index lies: the request record key it
 *   draws, and its window number when the record is drawn in several windows (`catalogUnitPlaces`). The Features list
 *   names a Linear record by it (OV-4400).
 * @property {number} selectedFeatureRecordIdx
 * @property {CatalogOrthogroupRow[]} orthogroups
 * @property {CatalogOrthogroupRow[]} collinearGroups
 * @property {OrthogroupFeatureIndex} featureOrthogroupIndex
 * @property {CatalogAnnotationRow[]} annotations
 * @property {CatalogComparisonMatchRow[]} comparisonMatches
 * @property {RenderedIdentityCollection[]} renderedIdentitiesByResult
 * @property {Map<string, CatalogFeatureProjection>[]} renderedFeaturesByResult Each Result's rendered features by
 *   rendered ID.
 * @property {CatalogFeatureProjection[][]} biologicalFeaturesByResult
 * @property {Map<string, CatalogFeatureProjection>[]} renderedByIdentityByResult
 * @property {Map<string, { resultIndex: number, renderedId: RenderedFeatureId }[]>} renderedTargetsByOverrideKey
 * @property {Map<string, Set<number>>} resultIndexesByRenderedId
 * @property {Readonly<CatalogScalarMetrics>} scalarMetrics
 */

/**
 * The runtime admission: the validated catalog and its derived editor
 * projections. It is never persisted.
 * @typedef {FeatureCatalogFeatureState & {
 *   catalog: FeatureCatalog,
 *   mode: string,
 *   resultNames: readonly string[],
 *   featureState: FeatureCatalogFeatureState,
 *   nameIndex: { value: CatalogNameIndex | null }
 * }} FeatureCatalogAdmission
 */

/**
 * The catalog rows the record and feature names read
 * (`app/similarity-alignment.js`), from the raw rows of one catalog object.
 * `catalogNameIndex` builds it on the first read after an admission and keeps
 * it in that admission's `nameIndex` cell (CW-06 row M2).
 * @typedef {object} CatalogNameIndex
 * @property {object} catalog The raw catalog object the rows are from.
 * @property {readonly CatalogBiologicalFeatureRow[]} rows Every item's biological features, in item order.
 * @property {(anchor: { recordKey?: unknown, biologicalFeatureId?: unknown }) => CatalogBiologicalFeatureRow | undefined} featureOf
 *   The first row of the anchor's record key and biological feature ID.
 * @property {ReadonlyMap<string, readonly CatalogBiologicalFeatureRow[]>} rowsByRecord Each record key's rows, in item
 *   order.
 */

/**
 * The state one admission traversal builds up while it walks the catalog items.
 * @typedef {Omit<FeatureCatalogFeatureState, 'featureRecordIds' | 'featureRecordPlaces' | 'selectedFeatureRecordIdx' | 'featureOrthogroupIndex'> & {
 *   mode: string,
 *   recordKeys: string[],
 *   recordPlaceOfUnit: Map<string, LinearUnitPlace>,
 *   recordIndexByKey: Map<string, number>,
 *   publicRecordIdByKey: Map<string, string>,
 *   orthogroupProjection: {
 *     registerFeature: (feature: CatalogFeatureProjection) => void,
 *     addGroup: (group: CatalogOrthogroupRow) => void,
 *     index: OrthogroupFeatureIndex
 *   },
 *   scalarMetrics: CatalogScalarMetrics
 * }} CatalogAdmissionContext
 */
const adoptedFeatureCatalogs = new WeakSet();
const featureCatalogAdmissions = new WeakMap();

/**
 * @param {unknown} value
 * @returns {value is Record<string, unknown>}
 */
const isObject = (value) => (
  value !== null && typeof value === 'object' && !Array.isArray(value)
);

/** @param {unknown} value */
const text = (value) => String(value ?? '').trim();

/**
 * Whether a value is one of the given values.
 * @param {readonly unknown[]} values
 * @param {unknown} value
 */
const oneOf = (values, value) => values.includes(value);

/**
 * @template T
 * @param {T} value
 * @returns {T}
 */
const cloneJson = (value) => {
  if (typeof structuredClone === 'function') return structuredClone(value);
  return JSON.parse(JSON.stringify(value));
};

const catalogError = () => new Error(FEATURE_CATALOG_RELOAD_MESSAGE);

/**
 * @param {Record<string, unknown> | null | undefined} feature
 * @param {readonly (Record<string, unknown> | null | undefined)[]} parts
 */
const normalizedFeatureStrand = (feature, parts) => {
  const strands = new Set((parts.length ? parts : [feature])
    .map((part) => {
      if (Number(part?.strand) === 1) return '+';
      if (Number(part?.strand) === -1) return '-';
      return text(part?.strand);
    })
    .filter((strand) => strand === '+' || strand === '-'));
  if (strands.size > 1) return 'mixed';
  if (strands.size === 1) return [...strands][0];
  return 'unstranded';
};

/** @param {Record<string, unknown> | null | undefined} feature */
const legacyAnchorProfile = (feature) => {
  const rawParts = feature?.location_parts ?? feature?.locationParts;
  const parts = Array.isArray(rawParts) && rawParts.length ? rawParts : [feature];
  const exactSingle = parts.length === 1
    && Number.isSafeInteger(locationPartBound(parts[0], 'start'))
    && Number.isSafeInteger(locationPartBound(parts[0], 'end'));
  return exactSingle ? {
    precision: 'exact',
    operator: 'single',
    partOrder: normalizedFeatureStrand(feature, parts) === 'unstranded'
      ? 'source-forward' : 'biological',
    strand: normalizedFeatureStrand(feature, parts)
  } : {
    precision: 'unavailable',
    operator: 'unknown',
    partOrder: 'ambiguous',
    strand: normalizedFeatureStrand(feature, parts)
  };
};

// What a catalog of schema 5 or older stored of the sequences is Python's
// `STORED_SEQUENCE_KEYS` (generated): a schema 6 row holds none of it, and a
// schema 6 item no `sequenceSources` and no `matchSpanReads` (what an export's match spans read).

/**
 * The amino acid sequence a row stored, by the alias the writer used.
 * @param {Record<string, unknown>} feature
 */
const storedAminoAcidSequence = (feature) => (
  Object.prototype.hasOwnProperty.call(feature, 'amino_acid_sequence')
    ? feature.amino_acid_sequence
    : feature.aminoAcidSequence
);

/**
 * Check what an older catalog item stored of the sequences, as admission
 * checked it before D5, so a catalog whose references do not resolve is still
 * refused: the whole-record sources hold sequences without whitespace, a
 * `translationFromAminoAcidSequence` mark stands for a stored amino acid
 * sequence and no `/translation` qualifier, and a `sequenceSourceIndex`
 * gives a non-empty sequence from a source of its record (no inline sequence
 * beside it). Python's validator (`select_feature_catalog_item`) checks the same.
 * @param {Record<string, unknown>} item An older catalog item.
 */
const checkStoredSequences = (item) => {
  const sequenceSources = item.sequenceSources === undefined ? [] : requireArray(item.sequenceSources);
  const sourceSequences = canonicalSequenceSourceStrings(sequenceSources);
  /** @type {Map<string, number[]> | null} */
  let recordUnits = null;
  requireArray(item.biologicalFeatures).forEach((feature) => {
    if (!isObject(feature)) throw catalogError();
    if (feature.translationFromAminoAcidSequence !== undefined) {
      const qualifiers = isObject(feature.qualifiers) ? feature.qualifiers : {};
      const aminoAcidSequence = storedAminoAcidSequence(feature);
      if (
        feature.translationFromAminoAcidSequence !== true
        || typeof aminoAcidSequence !== 'string'
        || !aminoAcidSequence.trim()
        || Object.prototype.hasOwnProperty.call(qualifiers, 'translation')
      ) {
        throw catalogError();
      }
    }
    if (feature.sequenceSourceIndex === undefined) return;
    recordUnits ??= catalogRecordUnits(item, requireArray(item.recordKeys).map(text));
    if (
      Object.prototype.hasOwnProperty.call(feature, 'nucleotide_sequence')
      || Object.prototype.hasOwnProperty.call(feature, 'nucleotideSequence')
      || !hasCatalogNucleotideSequence(feature, sequenceSources, sourceSequences, recordUnits.get(text(feature.recordKey))?.[0])
    ) {
      throw catalogError();
    }
  });
};

/**
 * Drop what an older catalog item stored of the sequences, giving back the
 * `/translation` qualifier that a `translationFromAminoAcidSequence` mark
 * stood for (Python's `_without_stored_sequences`).
 * @param {Record<string, unknown>} item An older catalog item that `checkStoredSequences` checked.
 */
const dropStoredSequences = (item) => {
  delete item.sequenceSources;
  delete item.matchSpanReads;
  requireArray(item.biologicalFeatures).forEach((feature) => {
    if (feature.translationFromAminoAcidSequence === true) {
      const qualifiers = isObject(feature.qualifiers) ? feature.qualifiers : {};
      feature.qualifiers = { ...qualifiers, translation: [text(storedAminoAcidSequence(feature))] };
    }
    STORED_SEQUENCE_KEYS.forEach((key) => { delete feature[key]; });
  });
};

// The twin of Python's `promote_legacy_feature_catalog`: schema 3, 4 or 5 to
// the current schema, without inventing values (the shared vectors in
// tests/fixtures/source-feature-index-alias-vectors.json).
// Every older schema stored the sequences; the current one holds none, so the
// promotion checks the stored references (`checkStoredSequences`) and drops
// them (`dropStoredSequences`).
// Schema 3 gains only safely inferred anchor profiles and source feature
// indexes: its writer named a duplicated stable identity
// `<stableFeatureId>~<source feature index>` and some writers stored no index
// (OV-269). Rendered features of schemas 3 and 4 gain `drawnSelector: null`:
// their drawn values are unknown until the next Generate, so live rule
// matching declines them.
/**
 * @param {unknown} catalog An unvalidated schema 3, 4 or 5 catalog.
 * @returns {FeatureCatalog}
 */
export const migrateLegacyFeatureCatalog = (catalog) => {
  if (!isObject(catalog) || !oneOf([
    LEGACY_FEATURE_CATALOG_SCHEMA, ANCHOR_FEATURE_CATALOG_SCHEMA, SEQUENCE_FEATURE_CATALOG_SCHEMA
  ], catalog.schema)) {
    throw catalogError();
  }
  const sourceSchema = catalog.schema;
  const migrated = cloneJson(catalog);
  migrated.schema = FEATURE_CATALOG_SCHEMA;
  requireArray(migrated.items).forEach((item) => {
    if (!isObject(item)) throw catalogError();
    checkStoredSequences(item);
    dropStoredSequences(item);
    if (sourceSchema === SEQUENCE_FEATURE_CATALOG_SCHEMA) return;
    requireArray(item.features).forEach((feature) => {
      if (!isObject(feature)) throw catalogError();
      feature.drawnSelector = null;
    });
    if (sourceSchema === ANCHOR_FEATURE_CATALOG_SCHEMA) return;
    requireArray(item.biologicalFeatures).forEach((feature) => {
      const stableId = text(feature.stableFeatureId);
      const biologicalId = text(feature.biologicalFeatureId);
      const suffix = stableId && biologicalId.startsWith(`${stableId}~`)
        ? biologicalId.slice(stableId.length + 1) : '';
      if (/^[0-9]+$/.test(suffix)
        && !nonnegativeIntegerAliasStatus(feature, SOURCE_FEATURE_INDEX_KEYS).supplied) {
        feature.sourceFeatureIndex = Number(suffix);
      }
      const profile = legacyAnchorProfile(feature);
      feature.anchorProfile = profile;
      if (profile.precision === 'exact'
        && !Array.isArray(feature.location_parts)
        && !Array.isArray(feature.locationParts)) {
        feature.location_parts = [{
          start: locationPartBound(feature, 'start'),
          end: locationPartBound(feature, 'end'),
          strand: profile.strand
        }];
      }
    });
  });
  // `migrated` is the clone of an object whose schema was just checked; its `items` passed `requireArray`.
  return /** @type {FeatureCatalog} */ (migrated);
};

/**
 * @param {unknown} profile
 * @returns {profile is CatalogAnchorProfile}
 */
const validAnchorProfile = (profile) => isObject(profile)
  && Object.keys(profile).sort().join(',') === 'operator,partOrder,precision,strand'
  && oneOf(['exact', 'fuzzy', 'unavailable'], profile.precision)
  && oneOf(['single', 'join', 'order', 'unknown'], profile.operator)
  && oneOf(['biological', 'source-forward', 'ambiguous'], profile.partOrder)
  && oneOf(['+', '-', 'unstranded', 'mixed'], profile.strand);

/**
 * Whether a biological feature row holds what admission checks of its fields: a valid anchor profile, no stored
 * sequence (schema 6) and a non-negative safe integer `sourceFeatureIndex` when it has one. Its label fields are
 * typed by their writers (`FeatureLabelFields`), not checked here.
 * @param {Record<string, unknown>} feature
 * @returns {feature is CatalogBiologicalFeatureRow}
 */
const isCatalogBiologicalRow = (feature) => validAnchorProfile(feature.anchorProfile)
  && !STORED_SEQUENCE_KEYS.some((key) => Object.prototype.hasOwnProperty.call(feature, key))
  && (
    !Object.prototype.hasOwnProperty.call(feature, 'sourceFeatureIndex')
    || (typeof feature.sourceFeatureIndex === 'number' && Number.isSafeInteger(feature.sourceFeatureIndex)
      && feature.sourceFeatureIndex >= 0)
  );

/** @param {unknown} value */
const requireArray = (value) => {
  if (!Array.isArray(value)) throw catalogError();
  return value;
};

/**
 * @param {unknown} value
 * @returns {value is CatalogDrawnSelector | null}
 */
const validDrawnSelector = (value) => value === null || (isObject(value)
  && Object.keys(value).sort().join(',') === 'hash,location,recordLocation'
  && Object.values(value).every((entry) => entry === null || (typeof entry === 'string' && entry)));

/**
 * Whether a rendered feature row holds what admission checks of its fields: valid drawn selector values (null in a
 * promoted schema 3 or 4 catalog). `renderedRowUnit` checks its `recordIndex`.
 * @param {Record<string, unknown>} feature
 * @returns {feature is CatalogRenderedFeatureRow}
 */
const isCatalogRenderedRow = (feature) => validDrawnSelector(feature.drawnSelector);

/** @param {unknown} value */
const normalizeRenderedId = (value) => text(value).replace(/__(?:part|line)\d+$/, '');

/** @returns {RenderedIdentityCollection} */
const createCatalogRenderedIdentityCollection = () => ({
  byRenderedId: new Map(),
  renderedIds: new Set(),
  ambiguousRenderedIds: new Set(),
  byStableId: new Map(),
  byStableRecordKey: new Map(),
  totalRenderedCount: 0
});

/**
 * @template T
 * @param {Map<string, T[]>} target
 * @param {string} key
 * @param {T} identity
 */
const addToIdentityList = (target, key, identity) => {
  if (!key) return;
  if (!target.has(key)) target.set(key, []);
  /** @type {T[]} */ (target.get(key)).push(identity); // set just above
};

/**
 * @param {RenderedIdentityCollection} collection
 * @param {{ renderedId: unknown, stableId: unknown, recordIndex: number, recordId: unknown, elementId: unknown }} identity
 */
const addCatalogRenderedIdentity = (collection, identity) => {
  const renderedId = normalizeRenderedId(identity.renderedId);
  const stableId = normalizeRenderedId(identity.stableId) || renderedId;
  if (!renderedId || collection.byRenderedId.has(renderedId)) throw catalogError();
  const normalized = {
    renderedId,
    stableId,
    recordIndex: identity.recordIndex,
    recordId: text(identity.recordId),
    elementId: text(identity.elementId) || renderedId
  };
  collection.byRenderedId.set(renderedId, normalized);
  collection.renderedIds.add(renderedId);
  addToIdentityList(collection.byStableId, stableId, normalized);
  addToIdentityList(
    collection.byStableRecordKey,
    `${stableId}\u001f${identity.recordIndex}`,
    normalized
  );
  collection.totalRenderedCount = collection.renderedIds.size;
};

/**
 * @param {unknown} recordKey
 * @param {unknown} biologicalFeatureId
 */
export const biologicalFeatureKey = (recordKey, biologicalFeatureId) => {
  const normalizedRecordKey = text(recordKey);
  const normalizedFeatureId = text(biologicalFeatureId);
  return normalizedRecordKey && normalizedFeatureId
    ? `${normalizedRecordKey}\u0000${normalizedFeatureId}`
    : '';
};

/**
 * The rendered features of a per-feature row's source identity in each Result
 * of an admission.
 * @param {RenderedTargetAddressing} addressing
 * @param {{ recordKey?: unknown, biologicalFeatureId?: unknown } | null | undefined} row
 */
export const featureRowTargets = (addressing, row) => (
  overrideKeyTargets(addressing, biologicalFeatureKey(row?.recordKey, row?.biologicalFeatureId))
);

/** @param {Record<string, unknown> | null | undefined} feature */
export const stableFeatureOverrideKey = (feature) => biologicalFeatureKey(
  feature?.record_key ?? feature?.recordKey,
  feature?.biological_feature_id ?? feature?.biologicalFeatureId
);

/**
 * @param {readonly unknown[]} entries
 * @param {ReadonlySet<unknown>} knownFeatures
 * @param {[string, string][]} fields The `[record field, feature field]` pairs each entry names.
 */
const validateReferences = (entries, knownFeatures, fields) => {
  entries.forEach((entry) => {
    if (!isObject(entry)) throw catalogError();
    fields.forEach(([recordField, featureField]) => {
      const recordKey = text(entry[recordField]);
      const featureId = text(entry[featureField]);
      if (!recordKey && !featureId) return;
      if (!knownFeatures.has(biologicalFeatureKey(recordKey, featureId))) {
        throw catalogError();
      }
    });
  });
};

/** @param {readonly unknown[]} sequenceSources */
const canonicalSequenceSourceStrings = (sequenceSources) => (
  sequenceSources.map((source) => {
    if (
      !isObject(source)
      || typeof source.sequence !== 'string'
      || !source.sequence
      || /\s/.test(source.sequence)
    ) {
      throw catalogError();
    }
    return source.sequence;
  })
);

/**
 * @template T
 * @param {Map<string, T[]>} target
 * @param {string} key
 * @param {T} value
 */
const rememberRenderedTarget = (target, key, value) => {
  if (!key) return;
  if (!target.has(key)) target.set(key, []);
  /** @type {T[]} */ (target.get(key)).push(value); // set just above
};

/**
 * @param {Map<string, Set<number>>} target
 * @param {string} renderedId
 * @param {number} resultIndex
 */
const rememberRenderedResultIndex = (target, renderedId, resultIndex) => {
  if (!target.has(renderedId)) target.set(renderedId, new Set());
  /** @type {Set<number>} */ (target.get(renderedId)).add(resultIndex); // set just above
};

/**
 * The drawn units of each record a catalog item names, by record key, in drawing order (`catalogUnitRecords`), read
 * here as admission reads every catalog field.
 * @param {Record<string, unknown>} item
 * @param {readonly string[]} recordKeys
 * @returns {Map<string, number[]>}
 */
const catalogRecordUnits = (item, recordKeys) => {
  const windows = item.windowOf === undefined ? {} : item.windowOf;
  if (!isObject(windows) || Object.entries(windows).some(([unit, key]) => (
    !recordKeys.includes(unit) || typeof key !== 'string' || !key || recordKeys.includes(key)
  ))) throw catalogError();
  /** @type {Map<string, number[]>} */
  const units = new Map();
  catalogUnitRecords(recordKeys, windows).recordKeys.forEach((key, unitIndex) => {
    units.set(key, [...(units.get(key) ?? []), unitIndex]);
  });
  return units;
};

/**
 * The record index of each record a catalog item's rows name: the index of its first drawn unit in the item, as
 * Python writes its rows. A record drawn in windows enters the catalog's record index under that unit's index there,
 * and each of its units names its place in `recordPlaceOfUnit` (the record a drawn index draws, OV-4400, and its
 * window, `catalogUnitPlaces`).
 * @param {Map<string, number[]>} recordUnits `catalogRecordUnits`
 * @param {readonly string[]} recordKeys
 * @param {unknown} windowOf The item's `windowOf`, which `catalogRecordUnits` validated.
 * @param {Pick<CatalogAdmissionContext, 'recordIndexByKey' | 'recordPlaceOfUnit'>} context
 * @returns {Map<string, number>}
 */
const itemRecordIndexes = (recordUnits, recordKeys, windowOf, context) => {
  const indexes = new Map([...recordUnits].map(([recordKey, units]) => [recordKey, units[0]]));
  catalogUnitPlaces({ items: [{ recordKeys, windowOf }] }).forEach((place, unitKey) => {
    if (!context.recordPlaceOfUnit.has(unitKey)) context.recordPlaceOfUnit.set(unitKey, place);
  });
  indexes.forEach((unitIndex, recordKey) => {
    if (!context.recordIndexByKey.has(recordKey)) {
      context.recordIndexByKey.set(recordKey, /** @type {number} */ (context.recordIndexByKey.get(recordKeys[unitIndex])));
    }
  });
  return indexes;
};

/**
 * The drawn unit of a rendered row, by its index in the item: a row of a record drawn in windows names its unit
 * (OV-2717); any other row lies in its record's only unit and names none. The key of a row joins the record key and
 * the feature ID by NUL, so a known key does not prove the record key: it must be one of the item's (OV-567). null
 * when the row breaks either rule.
 * @param {Record<string, unknown>} feature
 * @param {Map<string, number[]>} recordUnits `catalogRecordUnits`
 * @param {readonly string[]} recordKeys
 * @returns {number | null}
 */
const renderedRowUnit = (feature, recordUnits, recordKeys) => {
  const recordKey = text(feature.recordKey);
  const units = recordUnits.get(recordKey);
  const named = feature.recordIndex;
  if (!units) return null;
  if (recordKeys.includes(recordKey)) return named === undefined ? units[0] : null;
  return typeof named === 'number' && units.includes(named) ? named : null;
};

/**
 * @param {unknown} item
 * @param {FeatureCatalogResult | null | undefined} result
 * @param {number} resultIndex
 * @param {CatalogAdmissionContext} context
 */
function* validateAndProjectCatalogItem(item, result, resultIndex, context) {
  if (
    !isObject(item)
    || item.resultIndex !== resultIndex
    || text(item.resultName) !== text(result?.name)
  ) {
    throw catalogError();
  }

  const recordKeys = requireArray(item.recordKeys).map(text);
  if (recordKeys.some((recordKey) => !recordKey) || new Set(recordKeys).size !== recordKeys.length) {
    throw catalogError();
  }
  recordKeys.forEach((recordKey) => {
    if (!context.recordIndexByKey.has(recordKey)) {
      context.recordIndexByKey.set(recordKey, context.recordKeys.length);
      context.recordKeys.push(recordKey);
    }
  });
  const recordUnits = catalogRecordUnits(item, recordKeys);
  itemRecordIndexes(recordUnits, recordKeys, item.windowOf, context);
  // Schema 6 stores no sequence (a promoted older catalog dropped them), nor what an export's match spans read.
  if (Object.prototype.hasOwnProperty.call(item, 'sequenceSources') || Object.prototype.hasOwnProperty.call(item, 'matchSpanReads')) {
    throw catalogError();
  }
  const biologicalFeatures = requireArray(item.biologicalFeatures);
  const knownFeatures = new Set();
  /** @type {Map<string, (number | null)[]>} */
  const sourceIndexesByStableIdentity = new Map();
  /** @type {Map<string, CatalogFeatureProjection>} */
  const biologicalByKey = new Map();
  /** @type {CatalogFeatureProjection[]} */
  const expandedBiological = [];
  for (const feature of biologicalFeatures) {
    if (!isObject(feature) || !isCatalogBiologicalRow(feature)) throw catalogError();
    const sourceFeatureIndex = nonnegativeIntegerAliasStatus(
      feature,
      SOURCE_FEATURE_INDEX_KEYS
    );
    if (!sourceFeatureIndex.valid) throw catalogError();
    const recordKey = text(feature.recordKey);
    const featureId = text(feature.biologicalFeatureId);
    const key = biologicalFeatureKey(recordKey, featureId);
    if (
      !key
      || !recordUnits.has(recordKey)
      || knownFeatures.has(key)
    ) {
      throw catalogError();
    }
    const stableId = text(feature.stableFeatureId) || featureId;
    const stableIdentity = biologicalFeatureKey(recordKey, stableId);
    if (!sourceIndexesByStableIdentity.has(stableIdentity)) {
      sourceIndexesByStableIdentity.set(stableIdentity, []);
    }
    /** @type {(number | null)[]} */ (sourceIndexesByStableIdentity.get(stableIdentity)).push( // set just above
      sourceFeatureIndex.supplied ? sourceFeatureIndex.value : null
    );
    knownFeatures.add(key);
    const recordId = text(feature.record_id ?? feature.recordId);
    if (recordId && !context.publicRecordIdByKey.has(recordKey)) {
      context.publicRecordIdByKey.set(recordKey, recordId);
    }
    const expanded = expandBiologicalFeature(feature, context.recordIndexByKey.get(recordKey) ?? 0);
    context.orthogroupProjection.registerFeature(expanded);
    biologicalByKey.set(key, expanded);
    expandedBiological.push(expanded);
    yield;
  }
  sourceIndexesByStableIdentity.forEach((sourceIndexes) => {
    if (
      sourceIndexes.length > 1
      && (
        sourceIndexes.some((sourceIndex) => sourceIndex === null)
        || new Set(sourceIndexes).size !== sourceIndexes.length
      )
    ) {
      throw catalogError();
    }
  });
  expandedBiological.forEach((feature) => {
    // Record keys belong to the request's mode; per-feature edits name it (R2).
    feature.scope = context.mode;
  });
  context.biologicalFeatures.push(...expandedBiological);
  context.biologicalFeaturesByResult[resultIndex] = expandedBiological;
  context.scalarMetrics.biologicalFeatureCount += expandedBiological.length;

  const svgIds = new Set();
  const features = requireArray(item.features);
  /** @type {Map<string, CatalogRenderedFeatureRow[]>} */
  const renderedByKey = new Map();
  /** @type {Map<string, CatalogFeatureProjection>} */
  const renderedFeatures = new Map();
  /** @type {Map<string, CatalogFeatureProjection>} */
  const renderedByIdentity = new Map();
  const renderedIdentities = createCatalogRenderedIdentityCollection();
  for (const feature of features) {
    if (!isObject(feature)) throw catalogError();
    const svgId = text(feature.svgId);
    const key = biologicalFeatureKey(
      feature.recordKey,
      feature.biologicalFeatureId
    );
    const { recordIndex: namedUnit, ...row } = feature;
    const recordIndex = renderedRowUnit(feature, recordUnits, recordKeys);
    if (!svgId || svgIds.has(svgId) || !knownFeatures.has(key) || recordIndex === null
      || !isCatalogRenderedRow(feature)) {
      throw catalogError();
    }
    svgIds.add(svgId);
    rememberRenderedTarget(renderedByKey, key, feature);
    const biological = biologicalByKey.get(key);
    if (!biological) throw catalogError();
    // Catalog rows are not mutated after admission, so projections share
    // their nested values instead of holding another copy of each feature.
    const projectedFeature = {
      ...biological,
      ...row,
      drawn_record_index: recordIndex,
      fileIdx: context.recordIndexByKey.get(recordKeys[recordIndex]),
      record_idx: context.recordIndexByKey.get(recordKeys[recordIndex]),
      id: key,
      record_key: text(feature.recordKey),
      biological_feature_id: text(feature.biologicalFeatureId),
      stable_override_key: key,
      stable_feature_id: biological.stable_feature_id,
      stable_svg_id: biological.stable_svg_id,
      rendered_feature_svg_id: svgId,
      svg_id: svgId,
      fill_color: text(feature.fillColor),
      drawnSelector: feature.drawnSelector
    };
    context.orthogroupProjection.registerFeature(projectedFeature);
    context.extractedFeatures.push(projectedFeature);
    addCatalogRenderedIdentity(renderedIdentities, {
      renderedId: svgId,
      stableId: biological.stable_feature_id || feature.biologicalFeatureId || svgId,
      recordIndex,
      recordId: biological.record_id || feature.recordKey,
      elementId: svgId
    });
    rememberRenderedTarget(context.renderedTargetsByOverrideKey, key, {
      resultIndex,
      // The rendered ID is cast once, where the catalog produces it.
      renderedId: /** @type {RenderedFeatureId} */ (svgId)
    });
    rememberRenderedResultIndex(context.resultIndexesByRenderedId, svgId, resultIndex);
    renderedFeatures.set(svgId, projectedFeature);
    if (!renderedByIdentity.has(key)) renderedByIdentity.set(key, projectedFeature);
    yield;
  }
  context.renderedIdentitiesByResult[resultIndex] = renderedIdentities;
  context.renderedFeaturesByResult[resultIndex] = renderedFeatures;
  context.renderedByIdentityByResult[resultIndex] = renderedByIdentity;
  context.scalarMetrics.renderedFeatureCount += features.length;

  const orthogroups = requireArray(item.orthogroups);
  const knownGroupIds = new Set();
  const groupsById = new Map();
  for (const group of orthogroups) {
    if (!isObject(group)) throw catalogError();
    const groupId = text(group.id);
    if (!groupId || knownGroupIds.has(groupId)) throw catalogError();
    knownGroupIds.add(groupId);
    groupsById.set(groupId, group);
    const presentationScope = text(group.presentationScope);
    const hasPresentation = [
      'presentationScope',
      'collinearGroupScope',
      'groupKind'
    ].some((key) => Object.prototype.hasOwnProperty.call(group, key));
    if (hasPresentation) {
      const expectedKind = {
        adjacent_local: 'collinear_gene_group',
        global_collinear: 'orthogroup'
      }[presentationScope];
      if (
        !expectedKind
        || text(group.collinearGroupScope) !== presentationScope
        || text(group.groupKind) !== expectedKind
      ) {
        throw catalogError();
      }
    }
    const knownMembers = new Set();
    const members = requireArray(group.members);
    members.forEach((member) => {
      if (!isObject(member)) throw catalogError();
      const key = biologicalFeatureKey(
        member.recordKey,
        member.biologicalFeatureId
      );
      if (!knownFeatures.has(key) || knownMembers.has(key)) {
        throw catalogError();
      }
      knownMembers.add(key);
    });
    validateReferences(
      members,
      knownFeatures,
      [['recordKey', 'biologicalFeatureId']]
    );
    const expanded = expandOrthogroup(group, members, biologicalByKey, renderedByKey);
    context.orthogroupProjection.addGroup(expanded);
    context.orthogroups.push(expanded);
    if (text(expanded.scope) === 'cross_record' && text(expanded.presentationScope)) {
      context.collinearGroups.push(expanded);
    }
    yield;
  }
  context.scalarMetrics.orthogroupRecordCount += orthogroups.length;
  const comparisonMatches = requireArray(item.comparisonMatches);
  const knownMatchIds = new Set();
  for (const match of comparisonMatches) {
    if (!isObject(match)) throw catalogError();
    const matchIds = new Set(
      ['id', 'matchId', 'match_id']
        .filter((key) => Object.prototype.hasOwnProperty.call(match, key))
        .map((key) => text(match[key]))
        .filter(Boolean)
    );
    if (matchIds.size !== 1) throw catalogError();
    const matchId = [...matchIds][0];
    if (knownMatchIds.has(matchId)) throw catalogError();
    knownMatchIds.add(matchId);
    const groupIds = match.orthogroup_ids === undefined
      ? []
      : requireArray(match.orthogroup_ids).map(text);
    if (
      groupIds.some((groupId) => !groupId || !knownGroupIds.has(groupId))
      || new Set(groupIds).size !== groupIds.length
    ) {
      throw catalogError();
    }
    const hasPresentation = [
      'collinear_group_scope',
      'group_scope',
      'group_kind'
    ].some((key) => Object.prototype.hasOwnProperty.call(match, key));
    if (hasPresentation) {
      const scopeValues = ['collinear_group_scope', 'group_scope']
        .filter((key) => Object.prototype.hasOwnProperty.call(match, key))
        .map((key) => text(match[key]));
      const kindValues = ['group_kind']
        .filter((key) => Object.prototype.hasOwnProperty.call(match, key))
        .map((key) => text(match[key]));
      const scope = scopeValues[0] || '';
      const kind = kindValues[0] || '';
      const expectedKind = {
        adjacent_local: 'collinear_gene_group',
        global_collinear: 'orthogroup'
      }[scope];
      if (
        scopeValues.some((value) => !value || value !== scope)
        || kindValues.some((value) => !value || value !== kind)
        || !expectedKind
        || kind !== expectedKind
      ) {
        throw catalogError();
      }
      groupIds.forEach((groupId) => {
        const group = groupsById.get(groupId);
        if (
          text(group?.presentationScope) !== scope
          || text(group?.collinearGroupScope) !== scope
          || text(group?.groupKind) !== kind
        ) {
          throw catalogError();
        }
      });
    }
    ['query', 'subject'].forEach((role) => {
      const referencesKey = `${role}FeatureReferences`;
      const singularKey = biologicalFeatureKey(
        match[`${role}RecordKey`],
        match[`${role}BiologicalFeatureId`]
      );
      const hasSingular = Boolean(
        text(match[`${role}RecordKey`])
        || text(match[`${role}BiologicalFeatureId`])
      );
      if (hasSingular && (!singularKey || !knownFeatures.has(singularKey))) {
        throw catalogError();
      }
      if (match[referencesKey] === undefined) return;
      const referenceKeys = requireArray(match[referencesKey]).map((reference) => {
        if (!isObject(reference)) throw catalogError();
        const key = biologicalFeatureKey(
          reference.recordKey,
          reference.biologicalFeatureId
        );
        if (!key || !knownFeatures.has(key)) throw catalogError();
        return key;
      });
      if (
        referenceKeys.length === 0
        || new Set(referenceKeys).size !== referenceKeys.length
        || (referenceKeys.length === 1 && singularKey !== referenceKeys[0])
        || (referenceKeys.length > 1 && hasSingular)
      ) {
        throw catalogError();
      }
    });
    yield;
  }
  validateReferences(comparisonMatches, knownFeatures, [
    ['queryRecordKey', 'queryBiologicalFeatureId'],
    ['subjectRecordKey', 'subjectBiologicalFeatureId']
  ]);
  const annotations = requireArray(item.annotations);
  context.annotations.push(...cloneJson(annotations));
  context.comparisonMatches.push(...cloneJson(comparisonMatches));
  context.scalarMetrics.annotationCount += annotations.length;
  context.scalarMetrics.comparisonMatchCount += comparisonMatches.length;
};

/**
 * @param {FeatureCatalogAdmission | undefined} admission
 * @param {unknown} results
 * @param {unknown} mode
 */
const cachedAdmissionMatches = (admission, results, mode) => {
  if (!admission || !Array.isArray(results)) return false;
  const normalizedMode = text(mode).toLowerCase();
  if (normalizedMode && normalizedMode !== admission.mode) return false;
  return admission.resultNames.length === results.length
    && admission.resultNames.every((name, index) => name === text(results[index]?.name));
};

/**
 * Validate and project one current catalog in one admission traversal.
 *
 * The returned runtime object is never persisted. Its catalog-derived indexes
 * bind current Results to editor projections without rescanning catalog rows.
 * @param {unknown} catalog
 * @param {unknown} results
 * @param {FeatureCatalogAdmissionOptions} [options]
 * @returns {Generator<void, FeatureCatalogAdmission, void>}
 */
function* catalogAdmissionSteps(
  catalog, results, { adopt = false, mode = '' } = {}
) {
  const logicalResults = requireArray(results);
  if (!isObject(catalog) || !oneOf([
    LEGACY_FEATURE_CATALOG_SCHEMA, ANCHOR_FEATURE_CATALOG_SCHEMA, SEQUENCE_FEATURE_CATALOG_SCHEMA, FEATURE_CATALOG_SCHEMA
  ], catalog.schema)) {
    throw catalogError();
  }
  const cached = featureCatalogAdmissions.get(catalog);
  if (cachedAdmissionMatches(cached, logicalResults, mode)) {
    if (adopt) adoptedFeatureCatalogs.add(catalog);
    return cached;
  }

  // A current-schema `catalog` is the writer's format; its `items` pass `requireArray` below.
  const validated = catalog.schema !== FEATURE_CATALOG_SCHEMA
    ? migrateLegacyFeatureCatalog(catalog)
    : /** @type {FeatureCatalog} */ (adopt ? catalog : cloneJson(catalog));
  const items = requireArray(validated.items);
  if (items.length !== logicalResults.length) throw catalogError();

  const normalizedMode = text(mode).toLowerCase();
  const orthogroupProjection = createOrthogroupFeatureProjection();
  /** @type {CatalogAdmissionContext} */
  const context = {
    mode: normalizedMode,
    recordKeys: [],
    recordPlaceOfUnit: new Map(),
    recordIndexByKey: new Map(),
    publicRecordIdByKey: new Map(),
    extractedFeatures: [],
    biologicalFeatures: [],
    orthogroups: [],
    collinearGroups: [],
    annotations: [],
    comparisonMatches: [],
    renderedIdentitiesByResult: [],
    renderedFeaturesByResult: [],
    biologicalFeaturesByResult: [],
    renderedByIdentityByResult: [],
    renderedTargetsByOverrideKey: new Map(),
    resultIndexesByRenderedId: new Map(),
    orthogroupProjection,
    scalarMetrics: {
      resultCount: logicalResults.length,
      itemCount: items.length,
      recordCount: 0,
      renderedFeatureCount: 0,
      biologicalFeatureCount: 0,
      orthogroupRecordCount: 0,
      comparisonMatchCount: 0,
      annotationCount: 0
    }
  };
  recordSessionLifecycleEvent('catalog.admission-started', {
    resultCount: logicalResults.length
  });
  recordStructuralMetric('featureCatalogAdmissionCount', 1);
  for (const [resultIndex, item] of items.entries()) {
    yield* validateAndProjectCatalogItem(item, logicalResults[resultIndex], resultIndex, context);
  }

  context.scalarMetrics.recordCount = context.recordKeys.length;
  const featureRecordPlaces = context.recordKeys.map((unitKey) => context.recordPlaceOfUnit.get(unitKey)
    ?? { recordKey: unitKey, window: null });
  const featureRecordIds = featureRecordPlaces.map(({ recordKey }) => context.publicRecordIdByKey.get(recordKey) || recordKey);
  const featureOrthogroupIndex = orthogroupProjection.index;
  const scalarMetrics = Object.freeze({ ...context.scalarMetrics });
  const featureState = {
    extractedFeatures: context.extractedFeatures,
    biologicalFeatures: context.biologicalFeatures,
    featureRecordIds,
    featureRecordPlaces,
    selectedFeatureRecordIdx: 0,
    orthogroups: context.orthogroups,
    collinearGroups: context.collinearGroups,
    featureOrthogroupIndex,
    annotations: context.annotations,
    comparisonMatches: context.comparisonMatches,
    renderedIdentitiesByResult: context.renderedIdentitiesByResult,
    // Each Result's rendered features by rendered ID, so a mounted label or
    // feature element reaches its source identity (CW-02).
    renderedFeaturesByResult: context.renderedFeaturesByResult,
    // Each Result's biological features in source order, and its rendered
    // feature of each identity it draws: the Features list and search (R-5).
    biologicalFeaturesByResult: context.biologicalFeaturesByResult,
    renderedByIdentityByResult: context.renderedByIdentityByResult,
    renderedTargetsByOverrideKey: context.renderedTargetsByOverrideKey,
    resultIndexesByRenderedId: context.resultIndexesByRenderedId,
    scalarMetrics
  };
  const admission = Object.freeze({
    catalog: validated,
    mode: normalizedMode,
    resultNames: Object.freeze(logicalResults.map((result) => text(result?.name))),
    ...featureState,
    featureState,
    // Filled by `catalogNameIndex` on its first read (the freeze is shallow).
    nameIndex: { value: null }
  });
  featureCatalogAdmissions.set(validated, admission);
  featureCatalogAdmissions.set(catalog, admission);
  if (adopt) adoptedFeatureCatalogs.add(validated);
  recordStructuralMetric('featureCatalogSecondaryTraversalCount', 0);
  recordSessionLifecycleEvent('catalog.admission-completed', {
    resultCount: scalarMetrics.resultCount,
    itemCount: scalarMetrics.itemCount,
    recordCount: scalarMetrics.recordCount,
    renderedFeatureCount: scalarMetrics.renderedFeatureCount,
    biologicalFeatureCount: scalarMetrics.biologicalFeatureCount
  });
  return admission;
};

// Both callers exhaust the same admission traversal; scheduling changes no validation.
/**
 * @param {unknown} catalog An unvalidated catalog.
 * @param {FeatureCatalogResult[]} results
 * @param {FeatureCatalogAdmissionOptions} [options]
 * @returns {FeatureCatalogAdmission}
 */
export const admitFeatureCatalog = (catalog, results, options = {}) => {
  const steps = catalogAdmissionSteps(catalog, results, options);
  let step;
  do { step = steps.next(); } while (!step.done);
  return step.value;
};

/**
 * @param {unknown} catalog An unvalidated catalog.
 * @param {FeatureCatalogResult[]} results
 * @param {FeatureCatalogAdmissionOptions} [options]
 * @returns {Promise<FeatureCatalog>}
 */
export const validateFeatureCatalogForImport = async (catalog, results, options = {}) => {
  const steps = catalogAdmissionSteps(catalog, results, options);
  let deadline = performance.now() + 16;
  while (true) {
    const step = steps.next();
    if (step.done) return step.value.catalog;
    if (performance.now() >= deadline) {
      await new Promise((resolve) => setTimeout(resolve, 0));
      deadline = performance.now() + 16;
    }
  }
};

/**
 * @param {unknown} catalog An unvalidated catalog.
 * @param {FeatureCatalogResult[]} results
 * @param {FeatureCatalogAdmissionOptions} [options]
 * @returns {FeatureCatalog}
 */
export const validateFeatureCatalog = (catalog, results, options = {}) => (
  admitFeatureCatalog(catalog, results, options).catalog
);

/**
 * @param {unknown} catalog
 * @returns {catalog is FeatureCatalog} Only `admitFeatureCatalog` adds to the set, and only a checked catalog.
 */
export const isAdoptedFeatureCatalog = (catalog) => (
  typeof catalog === 'object' && catalog !== null && adoptedFeatureCatalogs.has(catalog)
);

/**
 * @param {CatalogBiologicalFeatureRow} feature
 * @param {string} stableId
 */
const selectorForFeature = (feature, stableId) => {
  if (isObject(feature.selector)) return cloneJson(feature.selector);
  const selector = {
    type: text(feature.type),
    start: feature.start ?? null,
    end: feature.end ?? null,
    strand: feature.strand ?? null,
    qualifiers: isObject(feature.qualifiers) ? feature.qualifiers : {},
    hash: stableId
  };
  return selector;
};

/**
 * The source text and the bounds of each part of a schema 5 feature's nucleotide sequence, read to check its stored
 * reference; null when the reference or a bound does not resolve.
 * @typedef {{ source: string, parts: { start: number, end: number, reverse: boolean }[] }} CatalogSequenceSlices
 */

/**
 * @param {Record<string, unknown> | null | undefined} feature An older catalog's biological row.
 * @param {readonly unknown[] | null | undefined} sequenceSources
 * @param {readonly string[] | null | undefined} sourceSequences
 * @param {number | undefined} expectedRecordIndex
 * @returns {CatalogSequenceSlices | null}
 */
const catalogNucleotideSlices = (
  feature,
  sequenceSources,
  sourceSequences,
  expectedRecordIndex
) => {
  const sourceIndex = feature?.sequenceSourceIndex;
  if (typeof sourceIndex !== 'number' || !Number.isInteger(sourceIndex)) return null;
  const source = sequenceSources?.[sourceIndex];
  if (
    !isObject(source)
    || typeof sourceSequences?.[sourceIndex] !== 'string'
    || !['linear-record', 'circular-reference'].includes(text(source.origin))
    || !Number.isInteger(source.recordIndex)
    || source.recordIndex !== expectedRecordIndex
  ) {
    return null;
  }
  const sourceSequence = sourceSequences[sourceIndex];
  const rawParts = feature?.location_parts ?? feature?.locationParts;
  const parts = Array.isArray(rawParts) && rawParts.length
    ? rawParts
    : [feature];
  /** @type {CatalogSequenceSlices['parts']} */
  const slices = [];
  for (const part of parts) {
    const start = locationPartBound(part, 'start');
    const end = locationPartBound(part, 'end');
    if (
      !Number.isInteger(start)
      || !Number.isInteger(end)
      || start < 0
      || end < start
      || end > sourceSequence.length
    ) {
      return null;
    }
    const strand = part?.strand ?? feature?.strand;
    slices.push({ start, end, reverse: strand === '-' || Number(strand) < 0 });
  }
  return { source: sourceSequence, parts: slices };
};

/**
 * Whether a feature's source reference gives a non-empty sequence, without building it. Sources hold no whitespace
 * (`canonicalSequenceSourceStrings`) and upper-casing never empties a text, so a non-empty bound is a non-empty part.
 * @param {Parameters<typeof catalogNucleotideSlices>} args
 */
const hasCatalogNucleotideSequence = (...args) => (
  catalogNucleotideSlices(...args)?.parts.some(({ start, end }) => end > start) === true
);

/** @param {unknown} value */
const firstQualifierValue = (value) => {
  const values = Array.isArray(value) ? value : [value];
  const selected = values.find((entry) => text(entry));
  return selected === undefined ? '' : String(selected);
};

/**
 * @param {CatalogFeatureProjection} feature
 * @returns {CatalogFeatureProjection}
 */
const restoreCompactBiologicalDefaults = (feature) => {
  const restored = feature;
  const qualifiers = isObject(restored.qualifiers)
    ? restored.qualifiers
    : {};
  [
    'protein_id',
    'locus_tag',
    'gene_id',
    'old_locus_tag',
    'gene',
    'product'
  ].forEach((field) => {
    if (!text(restored[field])) {
      const value = firstQualifierValue(qualifiers[field]);
      if (value) restored[field] = value;
    }
  });
  if (!text(restored.note)) {
    const note = firstQualifierValue(qualifiers.note);
    if (note) restored.note = Array.from(note).slice(0, 50).join('');
  }
  const parts = restored.location_parts ?? restored.locationParts;
  const start = locationPartBound(restored, 'start');
  const end = locationPartBound(restored, 'end');
  if (
    !Array.isArray(parts)
    && Number.isInteger(start)
    && Number.isInteger(end)
  ) {
    restored.location_parts = [{
      start,
      end,
      strand: restored.strand ?? '',
      display: `${start + 1}..${end}`
    }];
  }
  return restored;
};

/**
 * @param {CatalogBiologicalFeatureRow} feature
 * @param {number} recordIndex
 * @returns {CatalogFeatureProjection}
 */
const expandBiologicalFeature = (feature, recordIndex) => {
  const recordKey = text(feature.recordKey);
  const biologicalFeatureId = text(feature.biologicalFeatureId);
  const stableId = text(feature.stableFeatureId) || biologicalFeatureId;
  const sourceFeatureIndex = nonnegativeIntegerAliasStatus(
    feature,
    SOURCE_FEATURE_INDEX_KEYS
  );
  if (!sourceFeatureIndex.valid) throw catalogError();
  const overrideKey = biologicalFeatureKey(recordKey, biologicalFeatureId);
  const expanded = restoreCompactBiologicalDefaults({
    ...feature,
    id: overrideKey,
    record_key: recordKey,
    recordKey,
    biological_feature_id: biologicalFeatureId,
    biologicalFeatureId,
    stable_override_key: overrideKey,
    stable_feature_id: stableId,
    stable_svg_id: stableId,
    svg_id: stableId,
    fileIdx: recordIndex,
    record_idx: recordIndex,
    selector: selectorForFeature(feature, stableId)
  });
  if (sourceFeatureIndex.value !== null) {
    expanded.sourceFeatureIndex = sourceFeatureIndex.value;
    expanded.source_feature_index = sourceFeatureIndex.value;
    expanded.featureIndex = sourceFeatureIndex.value;
    expanded.feature_index = sourceFeatureIndex.value;
  }
  return expanded;
};

/**
 * @param {Record<string, unknown>} group An orthogroup row whose members admission checked.
 * @param {readonly CatalogOrthogroupMemberRow[]} members Its members.
 * @param {Map<string, CatalogFeatureProjection>} biologicalByKey
 * @param {Map<string, CatalogRenderedFeatureRow[]>} renderedByKey
 * @returns {CatalogOrthogroupRow}
 */
const expandOrthogroup = (group, members, biologicalByKey, renderedByKey) => ({
  ...cloneJson(group),
  members: members.map((member) => {
    const key = biologicalFeatureKey(
      member.recordKey,
      member.biologicalFeatureId
    );
    const biological = biologicalByKey.get(key);
    const renderedReferences = renderedByKey.get(key) || [];
    const rendered = renderedReferences.length === 1 ? renderedReferences[0] : null;
    const recordIndex = Number(biological?.record_idx);
    const stableId = text(biological?.stable_feature_id);
    return {
      ...cloneJson(member),
      record_key: text(member.recordKey),
      biological_feature_id: text(member.biologicalFeatureId),
      recordKey: text(member.recordKey),
      biologicalFeatureId: text(member.biologicalFeatureId),
      recordIndex: Number.isInteger(recordIndex) ? recordIndex : null,
      record_id: text(biological?.record_id),
      featureIndex: Number.isInteger(Number(biological?.feature_index))
        ? Number(biological?.feature_index)
        : null,
      stableFeatureSvgId: stableId,
      featureSvgId: stableId,
      renderedFeatureSvgId: text(rendered?.svgId),
      proteinId: text(biological?.protein_id),
      sourceProteinId: text(
        biological?.source_protein_id || biological?.protein_id
      ),
      start: biological?.start ?? null,
      end: biological?.end ?? null,
      strand: biological?.strand ?? null,
      gene: text(biological?.gene),
      locusTag: text(biological?.locus_tag),
      geneId: text(biological?.gene_id),
      oldLocusTag: text(biological?.old_locus_tag),
      product: text(biological?.product),
      note: text(biological?.note)
    };
  })
});

/**
 * @param {object} catalog An admitted catalog.
 * @param {{ mode?: string }} [options]
 * @returns {FeatureCatalogFeatureState}
 */
export const featureStateFromCatalog = (catalog, { mode = '' } = {}) => {
  const admission = featureCatalogAdmissions.get(catalog);
  const normalizedMode = text(mode).toLowerCase();
  if (
    !admission
    || (normalizedMode && normalizedMode !== admission.mode)
  ) {
    throw catalogError();
  }
  return admission.featureState;
};


/**
 * @param {object} catalog A raw catalog object.
 * @returns {CatalogNameIndex}
 */
const buildCatalogNameIndex = (catalog) => {
  const items = /** @type {Partial<FeatureCatalog>} */ (catalog).items;
  /** @type {CatalogBiologicalFeatureRow[]} */
  const rows = (Array.isArray(items) ? items : [])
    .flatMap((item) => {
      const features = item?.biologicalFeatures;
      return Array.isArray(features) ? features : [];
    });
  /** @param {Record<string, unknown> | null | undefined} row */
  const keyOf = (row) => `${row?.recordKey}\0${row?.biologicalFeatureId}`;
  /** @type {Map<string, CatalogBiologicalFeatureRow>} */
  const byKey = new Map();
  /** @type {Map<string, CatalogBiologicalFeatureRow[]>} */
  const rowsByRecord = new Map();
  rows.forEach((row) => {
    const key = keyOf(row);
    if (!byKey.has(key)) byKey.set(key, row);
    const recordKey = String(row?.recordKey || '');
    if (!recordKey) return;
    const recordRows = rowsByRecord.get(recordKey);
    if (recordRows) recordRows.push(row);
    else rowsByRecord.set(recordKey, [row]);
  });
  return { catalog, rows, featureOf: (anchor) => byKey.get(keyOf(anchor)), rowsByRecord };
};

/** @type {CatalogNameIndex} */
const EMPTY_CATALOG_NAME_INDEX = Object.freeze({
  catalog: Object.freeze({}), rows: Object.freeze([]), featureOf: () => undefined, rowsByRecord: new Map()
});

/**
 * The rows the record and feature names read from `catalog` (a raw object or
 * its Vue proxy). The index of an admitted catalog is built once and kept in
 * its admission, so a Generate that reuses the catalog walks no row again
 * (CW-02). A catalog without an admission is indexed for this call only, and
 * the miss is counted (`featureCatalogNameIndexMissCount`).
 * @param {unknown} catalog
 * @returns {CatalogNameIndex}
 */
export const catalogNameIndex = (catalog) => {
  const source = toRaw(catalog);
  if (!source || typeof source !== 'object') return EMPTY_CATALOG_NAME_INDEX;
  /** @type {FeatureCatalogAdmission | undefined} */
  const admission = featureCatalogAdmissions.get(source);
  if (!admission) {
    recordStructuralMetric('featureCatalogNameIndexMissCount', 1);
    return buildCatalogNameIndex(source);
  }
  // The admission is keyed by the catalog it validated and by its source: the
  // rows come from the catalog read.
  const cached = admission.nameIndex.value;
  if (cached?.catalog === source) return cached;
  const index = buildCatalogNameIndex(source);
  admission.nameIndex.value = index;
  return index;
};

// The catalog features of one committed Result (the displayed Result by
// default) from the admitted catalog, or null without a catalog: `biological`
// in source order, `rendered` by rendered ID, and `renderedByIdentity`, the
// rendered feature of each source identity the Result draws. `results` is the
// Result list the admission matches by name (the state's by default). `mode`
// is the mode of the drawing that owns the Result, given by the caller that
// holds that drawing; it scopes the catalog's rows to it. `recordPlaces` is the
// admission's `featureRecordPlaces`: where each drawn record index lies.
/**
 * The state fields this module reads; the app state and a drawing satisfy it.
 * @typedef {object} CatalogStateView
 * @property {{ value?: unknown }} [selectedResultIndex]
 * @property {{ value?: unknown }} [results]
 * @property {{ value?: FeatureCatalog | null }} [featureCatalog]
 */

/**
 * @param {CatalogStateView | null | undefined} state
 * @param {string} mode The mode of the drawing that owns the Result.
 * @param {unknown} [resultIndex]
 * @param {unknown} [results]
 */
export const resultCatalogFeatures = (state, mode, resultIndex = state?.selectedResultIndex?.value, results = state?.results?.value) => {
  const catalog = toRaw(state?.featureCatalog?.value);
  if (!catalog) return null;
  const index = Number(resultIndex) || 0;
  try {
    // `catalog` is set, so `state` is not null. A `results` that is not an array makes the admission throw, caught below.
    const admission = admitFeatureCatalog(catalog, /** @type {FeatureCatalogResult[]} */ (toRaw(results) || []), { mode });
    const rendered = admission.renderedFeaturesByResult[index];
    return rendered ? {
      biological: admission.biologicalFeaturesByResult[index] || [],
      rendered,
      renderedByIdentity: admission.renderedByIdentityByResult[index] || new Map(),
      recordPlaces: admission.featureRecordPlaces
    } : null;
  } catch {
    return null;
  }
};

// The rendered features of one committed Result by rendered ID; null without a catalog.
/**
 * @param {CatalogStateView | null | undefined} state
 * @param {string} mode The mode of the drawing that owns the Result.
 * @param {unknown} [resultIndex]
 */
export const resultRenderedFeatures = (state, mode, resultIndex) => (
  resultCatalogFeatures(state, mode, resultIndex)?.rendered || null
);

export const featureCatalogReloadMessage = FEATURE_CATALOG_RELOAD_MESSAGE;
