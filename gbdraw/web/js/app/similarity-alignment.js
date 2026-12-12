// @ts-check
/** @import { AlignmentResetReceipt } from '../services/session-active-config-contract.js' */
/**
 * @import { CanonicalAlignmentAnchorIdentity, CanonicalAlignmentRecordDecision, CanonicalRecordWindow,
 *   CanonicalSimilarityAlignmentPlan } from '../contracts/request.generated.js'
 */
import {
  ALIGNMENT_STALE_TEXT, diagnosticError, normalizeCaughtError, normalizeUserFacingError
} from '../utils/error-normalization.js';
import { errorText } from '../utils/error-text.js';
/** @import { ErrorTextPart, UserFacingError } from '../utils/error-normalization.js' */
/** @import { Wording } from '../utils/i18n.js' */
/** @import { DrawnFeatureIdsOf } from './legend-layout/composition-actions.js' */
import { msg, numberText, t, tm, tn } from '../utils/i18n.js';
import { plainTextLinearRecordLabel } from '../services/linear-comparisons.js';
import { linearRecordNames } from '../services/linear-sources.js';
import { recordTranslationsFor } from '../services/linear-record-layout.js';
import { canonicalRecordReverseComplement, cropFormReverseComplement, linearCardCropForm } from '../services/record-display-model.js';
/** @import { LinearSeq, WebState } from '../state.js' */
/** @import { DrawingId } from '../services/drawing-view.js' */
/** @import { GenerationPayload } from '../services/diagram-generation.js' */
/**
 * The ports through which the drawer, the preview binder, the result watchers, the drawing switch and the drawing list
 * reach the Similarity alignment owner and its review (R13); the root assigns them from this owner.
 * @typedef {object} SimilarityAlignmentPorts
 * @property {() => void} refreshCanvas
 * @property {() => string} editorDisabledReason
 * @property {() => void} arriveAtDrawing
 * @property {() => { status: 'busy', reason: string } | null} busy
 * @property {() => DrawingId} reviewDrawingId
 * @property {() => boolean} reviewIsShown Whether the review (or the work in flight) is the shown drawing's.
 * @property {(drawingId: DrawingId) => void} endReviewOf
 * @property {(drawingIds: readonly DrawingId[]) => void} endReviewOutside
 */
import { validateSimilarityAlignmentResetReceipt } from '../services/session-active-config-contract.js';
import {
  featureIdentity,
  orthogroupIdStatus
} from '../services/feature-identity.js';
import { CompositionMetadataError, materializeRecordTranslations } from './legend-layout/composition-actions.js';
import { isInternalProteinDisplayId, locationPartBound } from '../services/feature-utils.js';
import {
  alignmentFeatureName, alignmentRecordName, describeDirectionPreview, recordsNeedingChoice, resetPreviewView, shortRecordName
} from '../services/alignment-review-view.js';
import {
  anchorsAgree, classifyPlanAgainstCatalog, resetSourceMembers, restoredAxisTranslations, restoredPlacement
} from '../services/alignment-plan-facts.js';
import { cloneJsonData as cloneJson } from '../services/json-clone.js';
import { SIMILARITY_ALIGNMENT_PLAN_SCHEMA } from '../contracts/schema.generated.js';
import { ownEntry } from '../utils/own-entry.js';
import { catalogNameIndex } from '../services/feature-catalog.js';
import { committedResourceReadNameMap } from '../services/loaded-resource-names.js';

/**
 * @import { FeatureCatalog } from '../services/feature-catalog.js'
 * @import { AliasSource, CommittedRecord } from '../services/feature-identity.js'
 * @import { OrthogroupGroup, OrthogroupMember } from '../services/orthogroup-feature-metadata.js'
 * @import { CommittedCanonicalSession } from '../services/session-request.js'
 */

const { computed, ref, watch } = window.Vue;

/**
 * What the name helpers read of a catalog feature or an orthogroup member; any other field is ignored.
 * @typedef {{
 *   gene?: unknown, locus_tag?: unknown, locusTag?: unknown, product?: unknown, protein_id?: unknown,
 *   proteinId?: unknown, displayProteinId?: unknown, sourceProteinId?: unknown, start?: unknown,
 *   end?: unknown, strand?: unknown, type?: unknown, qualifiers?: Record<string, unknown> | null,
 *   sequenceFeature?: FeatureFacts | null
 * }} FeatureFacts
 * @typedef {import('../services/alignment-review-view.js').RecordNameEntry} RecordNameEntry
 * @typedef {import('../services/alignment-review-view.js').FeatureNameEntry} FeatureNameEntry
 * @typedef {import('../services/alignment-review-view.js').DisplayedStrand} DisplayedStrand
 * @typedef {{ groupId?: unknown, reference?: AliasSource | null, source?: string, mode?: string }} AlignmentStartOptions
 * @typedef {ReturnType<typeof reviewRows>[number]} ReviewRow One record of the Review panel.
 * @typedef {{
 *   mode?: string,
 *   records?: {
 *     recordKey?: unknown,
 *     windows: CanonicalRecordWindow[],
 *     presentation: { reverseComplement: boolean }
 *   }[]
 * } | null | undefined} CommittedAlignmentRequest The committed render request, as the helper request reads it.
 * @typedef {AliasSource & {
 *   start?: unknown, end?: unknown, strand?: unknown, hidden?: unknown, representative?: unknown, role?: unknown
 * }} OrthogroupMemberFacts A Similarity Group member.
 * @typedef {{
 *   recordKey: string, anchor: AnchorIdentity | null, status: string,
 *   beforeReverseComplement: boolean, afterReverseComplement: boolean,
 *   beforeArrow: DisplayedStrand, afterArrow: DisplayedStrand, exclusion: string | null,
 *   beforeCenterX: number | null, afterCenterX: number | null, translation: { x: number, y: number }
 * }} ProjectedRecord
 * @typedef {{
 *   status: 'projected', binding: string, records: ProjectedRecord[], selectionComplete: boolean,
 *   reference: { anchor: AnchorIdentity, beforeX: number, afterX: number, deltaX: number },
 *   geometryValidated: boolean, signature: string
 * }} ProjectedDirections
 * @typedef {{ status: 'stale', reason: string, binding: string }} StaleDirections
 * @typedef {{ mode: string, byRecordKey?: Record<string, string> }} DirectionIntent
 *   The Review panel's direction choice; `projectSimilarityAlignmentDirections` validates it.
 * @typedef {CanonicalAlignmentAnchorIdentity} AnchorIdentity The exact feature identity that a plan or a candidate names.
 * @typedef {{
 *   anchor: AnchorIdentity, displayName: string, sourceStart: number, sourceEnd: number,
 *   displayCenter: number | null, displayedStrand: DisplayedStrand, hidden: boolean,
 *   representative: boolean, role: string, usable: boolean, directEvidence: string[],
 *   strandRelation: 'same' | 'opposite' | 'unknown'
 * }} AlignmentCandidate A candidate of the helper response, as `validateCandidate` checks it.
 * @typedef {{
 *   kind: 'decision', recordKey: string, status: 'reference' | 'aligned' | 'skipped', rationale: string,
 *   reviewReason: string | null, anchor: AnchorIdentity | null, candidates: AlignmentCandidate[]
 * }} AlignmentDecision
 * @typedef {{
 *   kind: 'ambiguous', status?: undefined, recordKey: string, candidates: AlignmentCandidate[],
 *   directRbhCandidates: AnchorIdentity[], recommendedAnchor: AnchorIdentity, recommendationReason: string
 * }} AlignmentAmbiguity
 * @typedef {CanonicalAlignmentRecordDecision} AlignmentPlanRecord
 * @typedef {CanonicalSimilarityAlignmentPlan} AlignmentPlan
 * @typedef {{ anchor: AnchorIdentity, centerX: number }} ProjectionBeforeAnchor
 * @typedef {{
 *   anchor: AnchorIdentity, displayedStrand: DisplayedStrand, displayCenter: number | null, centerX: number | null
 * }} ProjectionVariantAnchor
 * @typedef {{ reverseComplement: boolean, axisY: number, anchors: ProjectionVariantAnchor[] }} ProjectionVariant
 * @typedef {{
 *   recordKey: string, beforeReverseComplement: boolean, base: { x: number, y: number }, beforeAxisY: number,
 *   beforeAnchors: ProjectionBeforeAnchor[], variants: ProjectionVariant[]
 * }} ProjectionRecord
 * @typedef {{
 *   binding: string, geometryOrientations: Record<string, boolean>, records: ProjectionRecord[]
 * }} AlignmentProjection Python's source-bound facts for both directions of every record.
 * @typedef {{
 *   schema: 2, status: 'resolved' | 'ambiguous', groupId: string, reference: AnchorIdentity,
 *   referenceDisplayedStrand: DisplayedStrand, referenceDisplayCenter: number,
 *   referenceSourceStart: number, referenceSourceEnd: number,
 *   records: (AlignmentDecision | AlignmentAmbiguity)[], plan: AlignmentPlan | null,
 *   projection: AlignmentProjection
 * }} AlignmentResolution The validated helper response: Python places every candidate on the committed request
 *   that the call names, and returns its projection (D5-13).
 * @typedef {{ recordKey: string, kind: 'select' | 'skip', anchor: AnchorIdentity | null }} AlignmentChoice
 * @typedef {{
 *   groupId: string, anchor: AnchorIdentity,
 *   identityIsUnique: boolean, hidden: boolean, representative: boolean, role: string
 * }} AlignmentMemberFacts A group member as a helper request names it: by its identity. Python reads its source
 *   coordinates and strand from the committed request (Python's `_member_candidate`); the page sends no copy.
 * @typedef {{
 *   recordKey: string, windows: CanonicalRecordWindow[], presentation: { reverseComplement: boolean }
 * }} AlignmentRequestRecord A displayed record of a helper request: its windows and orientation as the committed
 *   request stores them, which the page reads to check the projection. Python's `AlignmentHelperRecord` reads only
 *   the key: the committed request owns each record's windows and source length (D5).
 * @typedef {{
 *   schema: 2, groupId: string, records: AlignmentRequestRecord[], reference: AnchorIdentity,
 *   members: AlignmentMemberFacts[], directEdges: never[], choices: AlignmentChoice[]
 * }} AlignmentHelperRequest What the Worker helper resolves.
 * @typedef {{
 *   canonicalRequest: Record<string, unknown>, orientations: Record<string, boolean> | null, geometry?: boolean
 * }} AlignmentHelperProjection The committed request a helper call places every candidate on (Python's
 *   `AlignmentHelperProjection`): `orientations` are the directions the projection geometry is drawn after (null:
 *   every record flipped); `geometry: false` asks for the decisions only, and the reply's projection is null.
 * @typedef {{
 *   request: AlignmentHelperRequest, projection: AlignmentHelperProjection,
 *   resources: GenerationPayload['resources'], resourceNames: Readonly<Record<string, string>>
 * }} AlignmentHelperPayload What a helper call sends: the request, its projection, and the resources of the
 *   baseline's canonical Session the page stages, each read by the name `resourceNames` gives
 *   (`committedResourceReadNameMap`).
 */

/** @type {Set<string | null>} */
const REVIEW_REASONS = new Set([
  'only_usable_candidate', 'unique_direct_rbh',
  'unique_representative', 'deterministic_candidate_1'
]);
/** @type {Set<AlignmentDecision['status']>} */
const STATUSES = new Set(['reference', 'aligned', 'skipped']);
const RATIONALES = new Set([
  'reference',
  'user_selected',
  'only_usable_candidate',
  'unique_direct_rbh',
  'skipped_by_user',
  'skipped_no_candidate',
  'skipped_unmappable'
]);

/**
 * @param {unknown} value
 * @returns {value is Record<string, unknown>}
 */
const isObject = (value) => (
  value !== null && typeof value === 'object' && !Array.isArray(value)
);

/**
 * The value itself, known to be an object with exactly `keys`. Its fields stay unchecked:
 * a validator reads them from the result, so each check narrows the field it reads.
 * @template {string} K
 * @param {unknown} value
 * @param {readonly K[]} keys
 * @param {string} path
 * @returns {Record<K, unknown>}
 */
const exactObject = (value, keys, path) => {
  if (!isObject(value) || Object.keys(value).sort().join('\0') !== [...keys].sort().join('\0')) {
    throw new Error(`${path} has invalid fields.`);
  }
  return value;
};

// The checks of a reply field as type guards: the field has the type once its check has passed.
/**
 * @param {unknown} value
 * @returns {value is number}
 */
const isSafeInteger = (value) => Number.isSafeInteger(value);

/**
 * @param {unknown} value
 * @returns {value is number}
 */
const isFiniteNumber = (value) => Number.isFinite(value);

/**
 * @template {string | number | null} T
 * @param {readonly T[]} values
 * @param {unknown} value
 * @returns {value is T}
 */
const oneOf = (values, value) => /** @type {readonly unknown[]} */ (values).includes(value);

/**
 * @template T
 * @param {ReadonlySet<T>} values
 * @param {unknown} value
 * @returns {value is T}
 */
const inSet = (values, value) => /** @type {ReadonlySet<unknown>} */ (values).has(value);

/**
 * @param {unknown} value
 * @param {string} path
 */
const text = (value, path) => {
  if (typeof value !== 'string' || !value.trim() || value.includes('\0')) {
    throw new Error(`${path} must be non-empty text without NUL.`);
  }
  return value.trim();
};

/**
 * @param {unknown} value
 * @param {string} path
 * @returns {number | null}
 */
const nullableInteger = (value, path) => {
  if (value === null) return null;
  if (!isSafeInteger(value) || value < 0) {
    throw new Error(`${path} must be a non-negative integer or null.`);
  }
  return value;
};

/**
 * @param {unknown} left
 * @param {unknown} right
 */
const sameJson = (left, right) => JSON.stringify(left) === JSON.stringify(right);

/** @param {unknown} anchor */
const anchorKey = (anchor) => JSON.stringify(anchor);

/**
 * A displayed strand as the Review panel keeps it: `+`, `-`, or the English key of "unknown", worded with `tm` where it
 * shows (OV-3676).
 * @param {unknown} strand
 */
const strandKey = (strand) => (
  strand === 1 ? '+' : strand === -1 ? '-' : msg('unknown')
);
/** @param {unknown} strand */
const strandLabel = (strand) => tm(strandKey(strand));

/** @type {Readonly<Record<string, string>>} */
const rationaleLabels = Object.freeze({
  reference: msg('Exact reference'),
  user_selected: msg('Selected by user'),
  only_usable_candidate: msg('Only usable candidate'),
  unique_direct_rbh: msg('Unique direct RBH'),
  skipped_by_user: msg('Skipped by user'),
  skipped_no_candidate: msg('No usable candidate'),
  skipped_unmappable: msg('Candidate center outside the displayed crop')
});

// Direct evidence kinds between a candidate and the exact reference (Python edge kinds).
/** @type {Readonly<Record<string, string>>} */
const evidenceLabels = Object.freeze({
  rbh: msg('reciprocal best hit'),
  coortholog: msg('near-reciprocal hit'),
  record_local_paralog: msg('within-record paralog hit')
});

// Why a candidate is recommended, as a clause after its name ("Recommended: livU, …").
/** @type {Readonly<Record<string, string>>} */
const reviewReasonLabels = Object.freeze({
  only_usable_candidate: msg('the only usable candidate in this record'),
  unique_direct_rbh: msg('the only candidate with a reciprocal best hit'),
  unique_representative: msg('the only group representative among the candidates'),
  deterministic_candidate_1: msg('the first candidate in a fixed order; none stands out')
});

/**
 * @template T
 * @param {T} value
 * @returns {T}
 */
const deepFreeze = (value) => {
  if (!value || typeof value !== 'object' || Object.isFrozen(value)) return value;
  Object.values(value).forEach(deepFreeze);
  return Object.freeze(value);
};

/** @param {unknown[]} values */
const displayText = (...values) => values
  .flatMap((value) => Array.isArray(value) ? value : [value])
  .map((value) => String(value ?? '').trim())
  .find((value) => value && !isInternalProteinDisplayId(value)) || '';

/**
 * The facts of a feature's source: an enriched member's catalog feature (`sequenceFeature`, which the orthogroup owner
 * finds by identity), else the facts given. A member's own copy may be stale: a Session an older gbdraw wrote saved
 * its strand in the drawn direction (OV-3442).
 * @param {FeatureFacts} facts
 * @returns {FeatureFacts}
 */
const sourceFeature = (facts) => facts.sequenceFeature || facts;

// Human-readable names shared by Review, the direction and Reset previews, and
// the active-plan inspector, as data that `alignmentFeatureName` words where they show (OV-3676).
// Record keys and feature hashes stay binding-only.
/**
 * @param {{ biologicalFeatureId?: string }} anchor
 * @param {FeatureFacts} [facts]
 * @param {string} [fallback]
 * @returns {FeatureNameEntry}
 */
export const featureNameParts = (anchor, facts = {}, fallback = '') => {
  const feature = sourceFeature(facts);
  const qualifiers = feature.qualifiers || {};
  const gene = displayText(feature.gene, facts.gene, qualifiers.gene);
  const locusTag = displayText(feature.locus_tag, feature.locusTag,
    facts.locus_tag, facts.locusTag, qualifiers.locus_tag);
  const proteinId = displayText(facts.displayProteinId, feature.protein_id, feature.proteinId,
    facts.proteinId, facts.sourceProteinId, qualifiers.protein_id);
  const product = displayText(feature.product, facts.product, qualifiers.product);
  const name = gene || product || locusTag || proteinId
    || (fallback === anchor.biologicalFeatureId ? '' : displayText(fallback));
  if (name) {
    return { name, ids: [locusTag, proteinId].filter((value) => value && value !== name), type: '', coordinates: '' };
  }
  const start = locationPartBound(feature.start == null ? facts : feature, 'start');
  const end = locationPartBound(feature.end == null ? facts : feature, 'end');
  const coordinates = Number.isSafeInteger(start) && Number.isSafeInteger(end)
    ? `${numberText(start + 1)}..${numberText(end)} bp` : '';
  return { name: '', ids: [], type: displayText(feature.type, facts.type), coordinates };
};

// The name's parts, worded where they show; the ids are values, shown beside the name.
/**
 * @param {{ biologicalFeatureId?: string }} anchor
 * @param {Map<string, FeatureFacts>} displayFacts
 * @param {string} [fallback]
 */
const featureView = (anchor, displayFacts, fallback = '') => {
  const feature = featureNameParts(anchor, displayFacts.get(anchorKey(anchor)) || {}, fallback);
  return { feature, ids: feature.ids.join(' · ') };
};

// Presentation label or definition plus accession; the display position is
// appended only to tell otherwise identical records apart. The position stays a number,
// worded by `alignmentRecordName` where the name shows (OV-3676).
/**
 * @param {{
 *   recordKeys: string[],
 *   request?: Record<string, any> | null,
 *   linearSeqs?: readonly LinearSeq[],
 *   catalog?: FeatureCatalog | null
 * }} options
 * @returns {Map<string, RecordNameEntry>}
 */
const recordNames = ({ recordKeys, request = null, linearSeqs = [], catalog = null }) => {
  const { rowsByRecord } = catalogNameIndex(catalog);
  // A record's accession: the first of its catalog features that names one.
  /** @param {string} recordKey */
  const catalogAccession = (recordKey) => {
    for (const feature of rowsByRecord.get(recordKey) || []) {
      const id = displayText(feature?.record_id, feature?.recordId);
      if (id) return id;
    }
    return '';
  };
  // A record without its own Definition takes its File's (OV-436). The accession and
  // the label stay this panel's own: the accession is always added and is the short name.
  const fileNames = linearRecordNames(Array.isArray(linearSeqs) ? linearSeqs : []);
  const parts = recordKeys.map((recordKey) => {
    const record = request?.records?.find((/** @type {{ recordKey?: unknown, presentation?: { label?: unknown } | null } | null} */ entry) => entry?.recordKey === recordKey);
    const sequence = (Array.isArray(linearSeqs) ? linearSeqs : [])
      .find((entry) => String(entry?.uid || '') === recordKey);
    const definition = displayText(record?.presentation?.label, fileNames.get(recordKey)?.definition);
    const name = definition ? plainTextLinearRecordLabel(definition) : '';
    // The catalog is read only for a record whose File names no accession.
    const accession = displayText(sequence?.accession) || catalogAccession(recordKey);
    const fileName = displayText(sequence?.gb?.name, sequence?.gff?.name);
    const label = [...new Set([name, accession].filter(Boolean))].join(' · ')
      || (fileName ? plainTextLinearRecordLabel(fileName) : '');
    return { label, name: name || accession || label, accession: name && accession !== name ? accession : '' };
  });
  /** @type {Map<string, number>} */
  const counts = new Map();
  parts.forEach(({ label }) => counts.set(label, (counts.get(label) || 0) + 1));
  // A record without a label is named by its position, so it shares no label.
  return new Map(recordKeys.map((recordKey, index) => [recordKey, {
    ...parts[index], ordinal: index + 1,
    // Every label was counted above.
    duplicate: Boolean(parts[index].label) && /** @type {number} */ (counts.get(parts[index].label)) > 1
  }]));
};

/**
 * @param {AlignmentCandidate} candidate
 * @param {AlignmentHelperRequest} request
 * @param {Map<string, FeatureFacts>} [displayFacts]
 */
const candidateView = (candidate, request, displayFacts = new Map()) => {
  const key = anchorKey(candidate.anchor);
  const member = request.members.find(({ anchor }) => anchorKey(anchor) === key);
  if (!member) throw new Error('Alignment candidate has no current member facts.');
  const coordinates = `${numberText(candidate.sourceStart + 1)}..${numberText(candidate.sourceEnd)} bp`;
  const { feature, ids } = featureView(candidate.anchor, displayFacts, candidate.displayName);
  return {
    key,
    anchor: candidate.anchor,
    feature,
    ids,
    // The English keys of the evidence kinds, worded with `tm` where the panel shows them (OV-3676). A kind is helper
    // text: one the table does not hold is kept, and shown, as written (OV-573).
    evidence: candidate.directEvidence.map((kind) => Object.hasOwn(evidenceLabels, kind) ? evidenceLabels[kind] : kind),
    coordinates,
    displayedStrand: strandKey(candidate.displayedStrand),
    representative: candidate.representative,
    role: candidate.role || 'member',
    directEvidence: candidate.directEvidence.length ? candidate.directEvidence : ['None'],
    strandRelation: candidate.strandRelation,
    usable: candidate.usable
  };
};

/**
 * @param {AlignmentResolution} response
 * @param {AlignmentHelperRequest} request
 * @param {Map<string, FeatureFacts>} displayFacts
 * @param {Map<string, RecordNameEntry>} recordLabels
 */
const referenceView = (response, request, displayFacts, recordLabels) => {
  if (!request.members.some(({ anchor }) => sameJson(anchor, response.reference))) {
    throw new Error('Alignment reference has no current member facts.');
  }
  const { feature, ids } = featureView(response.reference, displayFacts);
  return {
    feature,
    ids,
    recordNames: recordLabels.get(response.reference.recordKey),
    recordKey: response.reference.recordKey,
    // Python's source coordinates of the reference, read from the committed request.
    coordinates: numberText(response.referenceSourceStart + 1) + '..'
      + numberText(response.referenceSourceEnd) + ' bp',
    displayedStrand: strandKey(response.referenceDisplayedStrand)
  };
};

/**
 * @param {AlignmentResolution} response
 * @param {AlignmentHelperRequest} request
 * @param {Map<string, FeatureFacts>} displayFacts
 * @param {Map<string, RecordNameEntry>} recordLabels
 */
const reviewRows = (response, request, displayFacts, recordLabels) => response.records
  .filter(({ recordKey }) => recordKey !== response.reference.recordKey)
  .map((record) => {
    const selectedAnchor = record.kind === 'ambiguous'
      ? record.recommendedAnchor
      : record.status === 'aligned' ? record.anchor : null;
    const reason = record.kind === 'ambiguous'
      ? record.recommendationReason
      : record.status === 'skipped' ? record.rationale : record.reviewReason;
    const recommendedKey = selectedAnchor && REVIEW_REASONS.has(reason)
      ? anchorKey(selectedAnchor) : null;
    return {
      recordKey: record.recordKey,
      recordNames: recordLabels.get(record.recordKey),
      candidates: record.candidates.filter(({ usable }) => usable)
        .map((candidate) => candidateView(candidate, request, displayFacts)),
      reason,
      recommendedKey,
      // The English key of why the candidate is recommended, worded with `tm` where the panel shows it (OV-3676).
      recommendationReasonLabel: recommendedKey
        // `recommendedKey` is set only when `REVIEW_REASONS` has the reason, so it is text.
        ? reviewReasonLabels[/** @type {string} */ (reason)] : null,
      choice: record.kind === 'ambiguous' ? null : selectedAnchor
        ? { kind: 'select', candidateKey: anchorKey(selectedAnchor) }
        : { kind: 'skip', candidateKey: null },
      unchanged: !selectedAnchor,
      repairRequired: false
    };
  });

/**
 * @param {AlignmentPlan} plan
 * @param {number} reversed
 */
const successfulSummary = (plan, reversed) => {
  const aligned = plan.records.filter(({ status }) => status === 'aligned').length;
  const explicitlySkipped = plan.records.filter(
    ({ rationale }) => rationale === 'skipped_by_user'
  ).length;
  const noCandidate = plan.records.filter(({ rationale }) => (
    rationale === 'skipped_no_candidate' || rationale === 'skipped_unmappable'
  )).length;
  const unchanged = plan.records.filter(({ status }) => status === 'reference').length;
  return deepFreeze({
    aligned,
    unchanged,
    explicitlySkipped,
    noCandidate,
    reversed,
    text: t('Alignment applied: {aligned} aligned, {unchanged} unchanged, {explicitlySkipped} explicitly skipped, {noCandidate} without a candidate, {reversed} reversed.',
      { aligned, unchanged, explicitlySkipped, noCandidate, reversed })
  });
};

const baseReverseComplement = canonicalRecordReverseComplement;

/**
 * @param {AlignmentPlan | null} plan
 * @param {{
 *   linearSeqs?: LinearSeq[],
 *   catalog?: FeatureCatalog | null,
 *   request?: Record<string, any> | null
 * }} [options]
 */
const inspectActivePlan = (plan, { linearSeqs = [], catalog = null, request = null } = {}) => {
  if (!plan || plan.schema !== SIMILARITY_ALIGNMENT_PLAN_SCHEMA || !Array.isArray(plan.records)) return null;
  const records = new Map(
    (Array.isArray(linearSeqs) ? linearSeqs : [])
      .map((record) => [record.uid, cropFormReverseComplement(linearCardCropForm(record))])
  );
  const factsOf = catalogNameIndex(catalog).featureOf;
  const nameOf = (/** @type {{ recordKey?: string, biologicalFeatureId?: string }} */ anchor) => alignmentFeatureName(featureNameParts(anchor, factsOf(anchor) || {}));
  const names = recordNames({ recordKeys: plan.records.map(({ recordKey }) => recordKey),
    request, linearSeqs, catalog });
  const reference = nameOf(plan.reference);
  const referenceRecord = names.get(plan.reference.recordKey);
  return deepFreeze({
    groupId: plan.groupId,
    // The collapsed inspector line: what the alignment holds fixed.
    summary: t('Aligned to {name} in {record}', { name: reference.name, record: shortRecordName(referenceRecord) }),
    reference: {
      ...plan.reference,
      label: reference.label,
      recordLabel: alignmentRecordName(referenceRecord).label
    },
    records: plan.records.map((decision) => {
      const recordName = alignmentRecordName(names.get(decision.recordKey));
      return {
        recordKey: decision.recordKey,
        recordLabel: recordName.label,
        recordName: recordName.name,
        recordDetail: recordName.detail,
        anchorLabel: decision.anchor ? nameOf(decision.anchor).label : t('Skip'),
        status: decision.status,
        rationale: decision.rationale,
        rationaleLabel: rationaleLabels[decision.rationale] ? tm(rationaleLabels[decision.rationale]) : decision.rationale,
        reversedFromSource: records.get(decision.recordKey) || false
      };
    })
  });
};

/**
 * @param {AliasSource | null | undefined} source
 * @param {string} path
 * @returns {AnchorIdentity}
 */
const anchorFromSource = (source, path) => {
  const identity = featureIdentity(source);
  if (
    !identity.usable
    || !identity.recordKey.supplied
    || !identity.biologicalId.supplied
  ) {
    throw new Error(`${path} does not have one canonical feature identity.`);
  }
  return {
    recordKey: identity.recordKey.value,
    biologicalFeatureId: identity.biologicalId.value,
    sourceFeatureIndex: identity.sourceIndex.supplied ? identity.sourceIndex.value : null,
    stableFeatureSvgId: identity.stableId.supplied ? identity.stableId.value : null
  };
};

/**
 * @param {unknown} value
 * @param {string} path
 * @returns {AnchorIdentity}
 */
const validateAnchor = (value, path) => {
  const raw = exactObject(value, [
    'recordKey',
    'biologicalFeatureId',
    'sourceFeatureIndex',
    'stableFeatureSvgId'
  ], path);
  const stableId = raw.stableFeatureSvgId === null
    ? null
    : text(raw.stableFeatureSvgId, `${path}.stableFeatureSvgId`);
  return {
    recordKey: text(raw.recordKey, `${path}.recordKey`),
    biologicalFeatureId: text(raw.biologicalFeatureId, `${path}.biologicalFeatureId`),
    sourceFeatureIndex: nullableInteger(raw.sourceFeatureIndex, `${path}.sourceFeatureIndex`),
    stableFeatureSvgId: stableId
  };
};

/**
 * @param {unknown} value
 * @param {string} path
 * @param {string} recordKey
 * @returns {AlignmentCandidate}
 */
const validateCandidate = (value, path, recordKey) => {
  const raw = exactObject(value, [
    'anchor', 'displayName', 'sourceStart', 'sourceEnd', 'displayCenter',
    'displayedStrand', 'hidden', 'representative', 'role', 'usable',
    'directEvidence', 'strandRelation'
  ], path);
  const anchor = validateAnchor(raw.anchor, `${path}.anchor`);
  if (anchor.recordKey !== recordKey || typeof raw.displayName !== 'string'
    || !isSafeInteger(raw.sourceStart) || !isSafeInteger(raw.sourceEnd)
    || raw.sourceStart < 0 || raw.sourceEnd < raw.sourceStart
    || (raw.displayCenter !== null && !isFiniteNumber(raw.displayCenter))
    || !oneOf([null, -1, 1], raw.displayedStrand)
    || typeof raw.hidden !== 'boolean' || typeof raw.representative !== 'boolean'
    || typeof raw.usable !== 'boolean' || typeof raw.role !== 'string'
    || !Array.isArray(raw.directEvidence)
    || raw.directEvidence.some((/** @type {unknown} */ evidence) => typeof evidence !== 'string')) {
    throw new Error(`${path} contains invalid candidate facts.`);
  }
  if (!oneOf(['same', 'opposite', 'unknown'], raw.strandRelation)) {
    throw new Error(`${path}.strandRelation is invalid.`);
  }
  // The checked fields, in the helper's order.
  return {
    anchor, displayName: raw.displayName, sourceStart: raw.sourceStart, sourceEnd: raw.sourceEnd,
    displayCenter: raw.displayCenter, displayedStrand: raw.displayedStrand, hidden: raw.hidden,
    representative: raw.representative, role: raw.role, usable: raw.usable,
    directEvidence: raw.directEvidence, strandRelation: raw.strandRelation
  };
};

/**
 * @param {unknown} value
 * @param {string} path
 * @returns {AlignmentDecision}
 */
const validateDecision = (value, path) => {
  const raw = exactObject(value, [
    'kind', 'recordKey', 'status', 'rationale', 'reviewReason', 'anchor',
    'candidates'
  ], path);
  if (raw.kind !== 'decision' || !inSet(STATUSES, raw.status)
    || !inSet(RATIONALES, raw.rationale)
    || (raw.reviewReason !== null && !inSet(REVIEW_REASONS, raw.reviewReason))
    || !Array.isArray(raw.candidates)) {
    throw new Error(`${path} contains an unknown decision value.`);
  }
  const recordKey = text(raw.recordKey, `${path}.recordKey`);
  const anchor = raw.anchor === null ? null : validateAnchor(raw.anchor, `${path}.anchor`);
  /** @type {AlignmentCandidate[]} */
  const candidates = raw.candidates.map((/** @type {unknown} */ candidate, /** @type {number} */ index) => (
    validateCandidate(candidate, `${path}.candidates[${index}]`, recordKey)
  ));
  if (anchor && anchor.recordKey !== recordKey) throw new Error(`${path}.anchor belongs to another record.`);
  const alignedRationales = new Set(['user_selected', 'only_usable_candidate', 'unique_direct_rbh']);
  const skippedRationales = new Set(['skipped_by_user', 'skipped_no_candidate', 'skipped_unmappable']);
  const valid = raw.status === 'reference'
    ? anchor !== null && raw.rationale === 'reference' && raw.reviewReason === null
    : raw.status === 'aligned'
      ? anchor !== null && alignedRationales.has(raw.rationale)
        && candidates.some((candidate) => candidate.usable && sameJson(candidate.anchor, anchor))
        && raw.reviewReason === (raw.rationale === 'user_selected' ? null : raw.rationale)
      : anchor === null && skippedRationales.has(raw.rationale)
        && raw.reviewReason === null;
  if (!valid) throw new Error(`${path} contains an invalid decision combination.`);
  return {
    kind: raw.kind,
    // The reply's own spelling, which `text` accepted above.
    recordKey: /** @type {string} */ (raw.recordKey),
    status: raw.status, rationale: raw.rationale, reviewReason: raw.reviewReason, anchor, candidates
  };
};

/**
 * @param {unknown} value
 * @param {string} path
 * @returns {AlignmentAmbiguity}
 */
const validateAmbiguity = (value, path) => {
  const raw = exactObject(value, [
    'kind', 'recordKey', 'candidates', 'directRbhCandidates',
    'recommendedAnchor', 'recommendationReason'
  ], path);
  if (raw.kind !== 'ambiguous' || !Array.isArray(raw.candidates)
    || raw.candidates.length < 2 || !oneOf(['unique_representative', 'deterministic_candidate_1'],
      raw.recommendationReason)) throw new Error(`${path} is not a valid ambiguity.`);
  const recordKey = text(raw.recordKey, `${path}.recordKey`);
  /** @type {AlignmentCandidate[]} */
  const candidates = raw.candidates.map((/** @type {unknown} */ candidate, /** @type {number} */ index) => (
    validateCandidate(candidate, `${path}.candidates[${index}]`, recordKey)
  ));
  const keys = new Set(candidates.map(({ anchor }) => anchorKey(anchor)));
  const recommendedAnchor = validateAnchor(raw.recommendedAnchor, `${path}.recommendedAnchor`);
  if (keys.size !== candidates.length || !candidates.some((candidate) => (
    candidate.usable && sameJson(candidate.anchor, recommendedAnchor)
  )) || !Array.isArray(raw.directRbhCandidates)) {
    throw new Error(`${path} contains invalid candidates or recommendation.`);
  }
  /** @type {AnchorIdentity[]} */
  const directRbhCandidates = raw.directRbhCandidates.map((/** @type {unknown} */ anchor, /** @type {number} */ index) => (
    validateAnchor(anchor, `${path}.directRbhCandidates[${index}]`)
  ));
  if (directRbhCandidates.some((anchor) => !keys.has(anchorKey(anchor)))) {
    throw new Error(`${path} contains unknown direct evidence.`);
  }
  return { kind: raw.kind, recordKey, candidates, directRbhCandidates, recommendedAnchor,
    recommendationReason: raw.recommendationReason };
};

/**
 * @param {unknown} value
 * @param {Pick<AlignmentResolution, 'groupId' | 'reference' | 'records'>} response
 * @param {string} path
 * @returns {AlignmentPlan}
 */
const validatePlan = (value, response, path) => {
  const raw = exactObject(value, ['schema', 'groupId', 'reference', 'records'], path);
  if (raw.schema !== SIMILARITY_ALIGNMENT_PLAN_SCHEMA || raw.groupId !== response.groupId || !Array.isArray(raw.records)
    || !sameJson(validateAnchor(raw.reference, `${path}.reference`), response.reference)) {
    throw new Error(`${path} does not match its resolution.`);
  }
  /** @type {AlignmentPlanRecord[]} */
  const records = raw.records.map((/** @type {unknown} */ record, /** @type {number} */ index) => {
    const decision = response.records[index];
    const fields = exactObject(record, [
      'recordKey', 'status', 'rationale', 'anchor'
    ], `${path}.records[${index}]`);
    if (!decision || decision.kind !== 'decision'
      || !sameJson(fields, {
        recordKey: decision.recordKey, status: decision.status,
        rationale: decision.rationale, anchor: decision.anchor
      })) throw new Error(`${path} differs from helper decisions.`);
    // A reply is JSON, and this record equals the checked decision's four fields as JSON.
    return /** @type {AlignmentPlanRecord} */ (fields);
  });
  return { schema: SIMILARITY_ALIGNMENT_PLAN_SCHEMA, groupId: raw.groupId,
    // `validateAnchor` accepted this anchor above; the plan keeps the reply's own object.
    reference: /** @type {AnchorIdentity} */ (raw.reference), records };
};

/**
 * @param {unknown} value
 * @param {AlignmentHelperRequest} request
 * @returns {AlignmentProjection}
 */
const validateProjection = (value, request) => {
  const raw = exactObject(value, ['binding', 'geometryOrientations', 'records'], 'alignment projection');
  const keys = request.records.map(({ recordKey }) => recordKey);
  if (typeof raw.binding !== 'string' || !/^[a-f0-9]{64}$/.test(raw.binding) || !Array.isArray(raw.records)
    || raw.records.length !== keys.length) throw new Error('Invalid alignment projection binding or coverage.');
  const orientations = exactObject(raw.geometryOrientations, keys, 'alignment projection.geometryOrientations');
  const known = new Set(request.members.map(({ anchor }) => anchorKey(anchor)));
  const finite = (/** @type {unknown} */ number) => { if (!Number.isFinite(number)) throw new Error('Nonfinite alignment placement.'); };
  raw.records.forEach((/** @type {unknown} */ recordValue, /** @type {number} */ index) => {
    const record = exactObject(recordValue, ['recordKey', 'beforeReverseComplement', 'base', 'beforeAxisY',
      'beforeAnchors', 'variants'], 'alignment projection record');
    if (record.recordKey !== keys[index] || typeof orientations[record.recordKey] !== 'boolean'
      || record.beforeReverseComplement !== baseReverseComplement(request.records[index])) {
      throw new Error('Alignment projection changed record orientation binding.');
    }
    const base = exactObject(record.base, ['x', 'y'], 'alignment projection base');
    [base.x, base.y, record.beforeAxisY].forEach(finite);
    /**
     * @param {unknown} anchors
     * @param {boolean} variant
     */
    const validateAnchors = (anchors, variant) => {
      if (!Array.isArray(anchors)) throw new Error('Alignment projection anchors must be an array.');
      const identities = new Set();
      anchors.forEach((/** @type {unknown} */ entryValue) => {
        const entry = exactObject(entryValue, variant ? ['anchor', 'displayedStrand', 'displayCenter', 'centerX']
          : ['anchor', 'centerX'], 'alignment projection anchor');
        const anchor = validateAnchor(entry.anchor, 'alignment projection anchor identity');
        const key = anchorKey(anchor);
        if (anchor.recordKey !== record.recordKey || !known.has(key) || identities.has(key)) {
          throw new Error('Alignment projection changed anchor coverage.');
        }
        identities.add(key);
        if (variant) {
          if (!oneOf([null, -1, 1], entry.displayedStrand)
            || (entry.displayCenter === null) !== (entry.centerX === null)) {
            throw new Error('Alignment projection contains invalid strand or center facts.');
          }
          if (entry.displayCenter !== null) finite(entry.displayCenter);
        }
        if (!variant || entry.centerX !== null) finite(entry.centerX);
      });
      return identities;
    };
    const beforeAnchors = validateAnchors(record.beforeAnchors, false);
    if (!Array.isArray(record.variants) || record.variants.length !== 2) {
      throw new Error('Alignment projection requires both absolute directions.');
    }
    record.variants.forEach((/** @type {unknown} */ variantValue, /** @type {number} */ direction) => {
      const variant = exactObject(variantValue, ['reverseComplement', 'axisY', 'anchors'], 'alignment projection variant');
      if (variant.reverseComplement !== Boolean(direction)) throw new Error('Invalid alignment direction variant.');
      finite(variant.axisY);
      const anchors = validateAnchors(variant.anchors, true);
      const expected = request.members.filter(({ anchor }) => anchor.recordKey === record.recordKey);
      if (anchors.size !== expected.length || expected.some(({ anchor }) => !anchors.has(anchorKey(anchor)))) {
        throw new Error('Alignment projection omitted a source anchor.');
      }
      if (variant.reverseComplement === record.beforeReverseComplement
        // `validateAnchors(variant.anchors, true)` above checked the list and each entry.
        && /** @type {ProjectionVariantAnchor[]} */ (variant.anchors).some(({ anchor, centerX }) => (centerX !== null) !== beforeAnchors.has(anchorKey(anchor)))) {
        throw new Error('Alignment projection changed current anchor mappability.');
      }
    });
  });
  // The reply's own object: the checks above cover every field of `AlignmentProjection`.
  return /** @type {AlignmentProjection} */ (raw);
};

// One transient resolver is shared by local previews and final helper admission.
/**
 * @param {{
 *   resolution: AlignmentResolution, intent: DirectionIntent, expectedBinding: unknown,
 *   choices?: AlignmentChoice[]
 * }} options
 * @returns {ProjectedDirections | StaleDirections}
 */
export const projectSimilarityAlignmentDirections = ({ resolution, intent, expectedBinding, choices = [] }) => {
  const facts = resolution?.projection;
  if (!facts) throw new Error('Source-bound alignment projection facts are required.');
  if (typeof expectedBinding !== 'string') throw new Error('An explicit alignment binding is required.');
  if (facts.binding !== expectedBinding) return deepFreeze({ status: 'stale', reason: 'binding_changed', binding: facts.binding });
  const mode = intent?.mode;
  if (!['keep', 'right', 'left', 'custom'].includes(mode)) throw new Error('Invalid alignment direction mode.');
  exactObject(intent, mode === 'custom' ? ['mode', 'byRecordKey'] : ['mode'], 'alignment direction intent');
  // Read only in Custom mode, where it is checked as an object and every entry below.
  const byRecordKey = /** @type {Record<string, string>} */ (intent.byRecordKey);
  if (mode === 'custom') {
    if (!isObject(intent.byRecordKey) || Object.entries(byRecordKey).some(([key, value]) => (
      !facts.records.some(({ recordKey }) => recordKey === key) || !['keep', 'right', 'left'].includes(value)
    ))) throw new Error('Invalid Custom alignment choices.');
  }
  if (!Array.isArray(choices)) throw new Error('Alignment choices must be an array.');
  const selectedChoices = new Map();
  choices.forEach((choice) => {
    exactObject(choice, ['recordKey', 'kind', 'anchor'], 'local alignment choice');
    const record = resolution.records.find(({ recordKey }) => recordKey === choice.recordKey);
    if (!record || choice.recordKey === resolution.reference.recordKey || selectedChoices.has(choice.recordKey)
      || !['select', 'skip'].includes(choice.kind)) throw new Error('Invalid local alignment choice.');
    if (choice.kind === 'skip' ? choice.anchor !== null : !record.candidates.some((candidate) => (
      candidate.usable && sameJson(candidate.anchor, validateAnchor(choice.anchor, 'local alignment anchor'))
    ))) throw new Error('Local alignment selection is not a usable Python candidate.');
    selectedChoices.set(choice.recordKey, choice);
  });
  const records = facts.records.map((fact, index) => {
    const row = resolution.records[index];
    const choice = selectedChoices.get(fact.recordKey);
    const decision = choice
      ? { status: choice.kind === 'select' ? 'aligned' : 'skipped', anchor: choice.anchor, rationale: 'skipped_by_user' }
      : row.kind === 'ambiguous' ? { status: 'ambiguous', anchor: null, rationale: 'selection_required' } : row;
    const current = fact.variants[Number(fact.beforeReverseComplement)];
    const selected = decision.anchor === null ? null : current.anchors.find(({ anchor }) => sameJson(anchor, decision.anchor));
    let exclusion = ['skipped', 'ambiguous'].includes(decision.status) ? decision.rationale : null;
    if (!exclusion && (!selected || selected.centerX === null)) exclusion = 'unusable_anchor';
    // Without an exclusion, `selected` is a usable anchor (checked above).
    if (!exclusion && /** @type {ProjectionVariantAnchor} */ (selected).displayedStrand === null) exclusion = 'unknown_strand';
    // A record key is free text from a Session (`constructor` must not read `Object.prototype`).
    const requested = mode === 'custom'
      ? (Object.hasOwn(byRecordKey, fact.recordKey) && byRecordKey[fact.recordKey]) || 'keep' : mode;
    const flip = !exclusion && requested !== 'keep'
      && /** @type {ProjectionVariantAnchor} */ (selected).displayedStrand !== (requested === 'right' ? 1 : -1);
    const afterReverseComplement = flip ? !fact.beforeReverseComplement : fact.beforeReverseComplement;
    const variant = fact.variants[Number(afterReverseComplement)];
    const afterAnchor = selected ? variant.anchors.find(({ anchor }) => sameJson(anchor, selected.anchor)) : null;
    if (!exclusion && afterAnchor?.centerX === null) throw new Error('Requested direction makes the selected anchor unusable.');
    return { recordKey: fact.recordKey, anchor: decision.anchor, status: decision.status,
      beforeReverseComplement: fact.beforeReverseComplement, afterReverseComplement,
      beforeArrow: selected?.displayedStrand ?? null, afterArrow: afterAnchor?.displayedStrand ?? null,
      exclusion, beforeCenterX: fact.beforeAnchors.find(({ anchor }) => sameJson(anchor, decision.anchor))?.centerX ?? null,
      afterCenterX: afterAnchor?.centerX ?? null,
      translation: { x: fact.base.x, y: fact.base.y + fact.beforeAxisY - variant.axisY } };
  });
  // The reference record is among the records, and its centers are checked finite next.
  const reference = /** @type {ProjectedRecord & { beforeCenterX: number, afterCenterX: number }} */ (
    records.find(({ recordKey }) => recordKey === resolution.reference.recordKey));
  const fact = /** @type {ProjectionRecord} */ (facts.records.find(({ recordKey }) => recordKey === reference.recordKey));
  if (!Number.isFinite(reference.beforeCenterX) || !Number.isFinite(reference.afterCenterX)) {
    throw new Error('The exact reference center is unavailable.');
  }
  const beforeX = reference.beforeCenterX + fact.base.x;
  reference.translation.x = beforeX - reference.afterCenterX;
  const deltaX = reference.translation.x - fact.base.x;
  if (!Number.isFinite(deltaX) || records.some(({ translation }) => !Number.isFinite(translation.y))) {
    throw new Error('Alignment correction is nonfinite.');
  }
  const signature = JSON.stringify({
    records: records.map(({ recordKey, anchor, status, afterReverseComplement }) => ({ recordKey, anchor, status, afterReverseComplement })),
    referenceBeforeX: beforeX, referenceDeltaX: deltaX
  });
  return deepFreeze({ status: 'projected', binding: facts.binding, records,
    selectionComplete: records.every(({ status }) => status !== 'ambiguous'),
    reference: { anchor: resolution.reference, beforeX, afterX: reference.afterCenterX + reference.translation.x, deltaX },
    geometryValidated: records.every(({ recordKey, afterReverseComplement }) => (
      facts.geometryOrientations[recordKey] === afterReverseComplement
    )), signature });
};

/**
 * The projection of the check before a Generate with a plan: the committed request its decisions are placed on, and
 * no geometry (the reply's projection is null).
 * @param {Record<string, unknown>} canonicalRequest
 * @returns {AlignmentHelperProjection}
 */
const decisionsOnlyProjection = (canonicalRequest) => ({ canonicalRequest, orientations: null, geometry: false });
/**
 * The resources of a baseline's canonical Session the resolver's Worker stages, with the name each is read by.
 * @param {AlignmentBaseline['canonical']} canonical
 */
const stagedResourcesOf = (canonical) => ({
  resources: canonical.resources,
  resourceNames: committedResourceReadNameMap({ webFiles: canonical.webFiles, resources: canonical.resources })
});

/**
 * The fields of a helper reply.
 * @param {unknown} value
 */
const helperReplyFields = (value) => exactObject(value, [
  'schema', 'status', 'groupId', 'reference', 'referenceDisplayedStrand',
  'referenceDisplayCenter', 'referenceSourceStart', 'referenceSourceEnd', 'records', 'plan', 'projection'
], 'alignment helper response');

/**
 * The decisions of a helper reply, checked against its request: every validator of a reply reads them.
 * @param {ReturnType<typeof helperReplyFields>} raw
 * @param {AlignmentHelperRequest} request
 * @returns {Omit<AlignmentResolution, 'projection'>}
 */
const validateDecisions = (raw, request) => {
  if (raw.schema !== SIMILARITY_ALIGNMENT_PLAN_SCHEMA || !oneOf(['resolved', 'ambiguous'], raw.status)
    || raw.groupId !== request.groupId || !Array.isArray(raw.records)
    || !oneOf([null, -1, 1], raw.referenceDisplayedStrand)
    || !isFiniteNumber(raw.referenceDisplayCenter)
    || !isSafeInteger(raw.referenceSourceStart) || !isSafeInteger(raw.referenceSourceEnd)
    || raw.referenceSourceStart < 0 || raw.referenceSourceEnd < raw.referenceSourceStart) {
    throw new Error('Alignment helper response does not match its request.');
  }
  const reference = validateAnchor(raw.reference, 'alignment helper response.reference');
  if (!sameJson(reference, request.reference)) {
    throw new Error('Alignment helper response changed the exact reference.');
  }
  // Any value can be asked for its `kind`; only a record of a known kind goes on to its validator.
  /** @type {(AlignmentDecision | AlignmentAmbiguity)[]} */
  const records = raw.records.map((/** @type {{ kind?: unknown } | null | undefined} */ record, /** @type {number} */ index) => (
    record?.kind === 'decision'
      ? validateDecision(record, `alignment helper response.records[${index}]`)
      : record?.kind === 'ambiguous'
        ? validateAmbiguity(record, `alignment helper response.records[${index}]`)
        : (() => { throw new Error('Alignment helper response contains an unknown record kind.'); })()
  ));
  const referenceDecision = records.find(({ recordKey }) => recordKey === reference.recordKey);
  if (referenceDecision?.kind !== 'decision' || referenceDecision.status !== 'reference'
    || !sameJson(referenceDecision.anchor, reference)
    || records.filter(({ status }) => status === 'reference').length !== 1) {
    throw new Error('Alignment helper response changed the exact reference decision.');
  }
  const expectedKeys = request.records.map(({ recordKey }) => recordKey);
  if (records.length !== expectedKeys.length
    || records.some((record, index) => record.recordKey !== expectedKeys[index])) {
    throw new Error('Alignment helper response changed displayed-record coverage.');
  }
  const known = new Set(request.members.map(({ anchor }) => anchorKey(anchor)));
  if (records.some((record) => (
    record.kind === 'decision'
      ? record.anchor !== null && !known.has(anchorKey(record.anchor))
      : record.candidates.some(({ anchor }) => !known.has(anchorKey(anchor)))
  ))) throw new Error('Alignment helper response contains an unknown group member.');
  const ambiguous = records.some(({ kind }) => kind === 'ambiguous');
  if ((raw.status === 'ambiguous') !== ambiguous) {
    throw new Error('Alignment helper response status does not match its records.');
  }
  /** @type {Omit<AlignmentResolution, 'projection'>} */
  const response = {
    schema: SIMILARITY_ALIGNMENT_PLAN_SCHEMA, status: raw.status, groupId: raw.groupId, reference,
    referenceDisplayedStrand: raw.referenceDisplayedStrand,
    referenceDisplayCenter: raw.referenceDisplayCenter,
    referenceSourceStart: raw.referenceSourceStart, referenceSourceEnd: raw.referenceSourceEnd,
    records, plan: /** @type {AlignmentPlan | null} */ (null)
  };
  if (raw.status === 'resolved') {
    if (raw.plan === null) throw new Error('Resolved alignment helper response has no plan.');
    response.plan = validatePlan(raw.plan, response, 'alignment helper response.plan');
  } else if (raw.plan !== null) {
    throw new Error('Ambiguous alignment helper response must not contain a plan.');
  }
  return response;
};

/**
 * A review's reply: the decisions, and the projection whose current placements agree with them.
 * @param {unknown} value
 * @param {AlignmentHelperRequest} request
 * @returns {AlignmentResolution}
 */
export const validateSimilarityAlignmentResolution = (value, request) => {
  const raw = helperReplyFields(value);
  const decided = validateDecisions(raw, request);
  const { records, reference } = decided;
  /** @type {AlignmentResolution} */
  const response = { ...decided, projection: validateProjection(raw.projection, request) };
  response.projection.records.forEach((fact, index) => {
    const current = fact.variants[Number(fact.beforeReverseComplement)];
    const candidates = records[index].candidates;
    candidates.forEach((candidate) => {
      const projected = current.anchors.find(({ anchor }) => sameJson(anchor, candidate.anchor));
      if (!projected || projected.displayedStrand !== candidate.displayedStrand
        || projected.displayCenter !== candidate.displayCenter) {
        throw new Error('Alignment projection disagrees with Python candidate facts.');
      }
    });
    if (fact.recordKey === reference.recordKey) {
      const selected = current.anchors.find(({ anchor }) => sameJson(anchor, reference));
      if (!selected || selected.displayedStrand !== raw.referenceDisplayedStrand
        || selected.displayCenter !== raw.referenceDisplayCenter) {
        throw new Error('Alignment projection changed the exact reference facts.');
      }
    }
  });
  return deepFreeze(response);
};

/**
 * The reply of the check before a Generate with a plan, which asks for no projection geometry (`geometry: false`):
 * the decisions only.
 * @param {unknown} value
 * @param {AlignmentHelperRequest} request
 */
export const validateSimilarityAlignmentCheck = (value, request) => {
  const raw = helperReplyFields(value);
  if (raw.projection !== null) throw new Error('The alignment check reply must not contain a projection.');
  validateDecisions(raw, request);
};

/**
 * @param {unknown} value
 * @param {string} path
 * @returns {DisplayedStrand}
 */
const strandValue = (value, path) => {
  if (value === 1 || value === '+' || String(value).trim() === '1') return 1;
  if (value === -1 || value === '-' || String(value).trim() === '-1') return -1;
  if (value === null || value === undefined
    || ['', 'undefined', 'unstranded', 'mixed'].includes(String(value).trim())) return null;
  throw new Error(`${path} has an invalid source strand.`);
};

/**
 * A feature's source location as an option names it, `start..end (strand)`, from the facts its name reads.
 * @param {FeatureFacts} facts
 */
const sourceLocationText = (facts) => {
  const feature = sourceFeature(facts);
  const start = locationPartBound(feature, 'start');
  const end = locationPartBound(feature, 'end');
  return `${Number.isSafeInteger(start) ? numberText(start + 1) : ''}..`
    + `${Number.isSafeInteger(end) ? numberText(end) : ''} `
    + `(${strandLabel(strandValue(feature.strand, 'Drawer reference strand'))})`;
};

/**
 * The baseline a repair starts from: the records where the shown Result draws them. A Result an older gbdraw drew has
 * no record keys to read a stale plan's placements by; the repair then starts from the committed placements, which
 * the next Generate draws (OV-3440; PD-OI-028: a stale plan is repaired, the Result kept).
 * @template T
 * @param {(options: { materializePlan: boolean, fromResult?: boolean }) => T} baseline
 * @returns {T}
 */
const repairBaseline = (baseline) => {
  try {
    return baseline({ materializePlan: true });
  } catch (cause) {
    if (!(cause instanceof CompositionMetadataError)) throw cause;
    return baseline({ materializePlan: true, fromResult: false });
  }
};

/**
 * The materialized Session for an operation that replaces every record placement, such as Reset record positions: a
 * Result an older gbdraw drew gives the committed placements, as a repair does (`repairBaseline`, OV-3538).
 * @param {(options: { materializePlan: boolean, fromResult?: boolean }) => { canonical: unknown }} baseline
 * @returns {() => CommittedCanonicalSession}
 */
const repairBaseSessionReader = (baseline) => () => /** @type {CommittedCanonicalSession} */ (
  repairBaseline(baseline).canonical);

/**
 * @param {{
 *   group: AliasSource | null | undefined, members: OrthogroupMemberFacts[],
 *   reference: AliasSource | null | undefined, request: CommittedAlignmentRequest, choices: AlignmentChoice[]
 * }} options
 * @returns {AlignmentHelperRequest}
 */
const buildHelperRequest = ({ group, members, reference, request, choices }) => {
  const groupStatus = orthogroupIdStatus(group);
  if (!groupStatus.valid || !groupStatus.supplied) {
    throw new Error('The selected Similarity Group identity is invalid.');
  }

  if (!request || request.mode !== 'linear' || !Array.isArray(request.records)) {
    throw new Error('Generate a Linear diagram before aligning a Similarity Group.');
  }
  const records = request.records.map((record, index) => {
    const recordKey = text(record?.recordKey, `renderRequest.records[${index}].recordKey`);
    // The windows go as the request stores them; the page checks the projection against them.
    return {
      recordKey,
      windows: record.windows.map(({ start, end, reverseComplement, column }) => ({ start, end, reverseComplement, column })),
      presentation: { reverseComplement: record.presentation.reverseComplement }
    };
  });
  const displayedRecords = new Set(records.map(({ recordKey }) => recordKey));
  const normalizedMembers = members.map((member, index) => {
    const anchor = anchorFromSource(member, `Similarity Group member ${index + 1}`);
    if (!displayedRecords.has(anchor.recordKey)) {
      throw new Error(`Similarity Group member ${index + 1} has invalid display facts.`);
    }
    return {
      source: member,
      canonicalKey: `${anchor.recordKey}\0${anchor.biologicalFeatureId}`,
      payload: {
        groupId: groupStatus.value,
        anchor,
        identityIsUnique: true,
        hidden: Boolean(member?.hidden),
        representative: Boolean(member?.representative),
        role: String(member?.role || '')
      }
    };
  });
  /** @type {Map<string, number>} */
  const identityCounts = new Map();
  normalizedMembers.forEach(({ canonicalKey }) => {
    identityCounts.set(canonicalKey, (identityCounts.get(canonicalKey) || 0) + 1);
  });
  normalizedMembers.forEach((member) => {
    member.payload.identityIsUnique = identityCounts.get(member.canonicalKey) === 1;
  });
  const exactReference = anchorFromSource(reference, 'Alignment reference');
  const referenceKey = `${exactReference.recordKey}\0${exactReference.biologicalFeatureId}`;
  if (identityCounts.get(referenceKey) !== 1) {
    throw new Error('The clicked feature is not a unique member of this Similarity Group.');
  }
  // `identityCounts` holds `referenceKey` exactly once, so the member is found.
  const exactMember = /** @type {(typeof normalizedMembers)[number]} */ (
    normalizedMembers.find(({ canonicalKey }) => canonicalKey === referenceKey));
  if (!anchorsAgree(exactMember.payload.anchor, exactReference)) {
    throw new Error('The reference identity conflicts with current group metadata.');
  }

  return deepFreeze({
    schema: SIMILARITY_ALIGNMENT_PLAN_SCHEMA,
    groupId: groupStatus.value,
    records,
    reference: exactMember.payload.anchor,
    members: normalizedMembers.map(({ payload }) => payload),
    // Direct evidence comes from the committed orthogroup resource in the Worker.
    directEdges: [],
    choices: cloneJson(choices)
  });
};

/**
 * @param {SimilarityAlignmentActionsOptions['state']} state
 * @param {string[]} recordKeys
 */
const replacementTranslations = (state, recordKeys) => recordTranslationsFor(
  state.linearRecordTranslations.value,
  recordKeys
);


/**
 * One alignment run that the composition root executes as a candidate (R13):
 * the root commits `orientations` to the record display intent.
 * @typedef {object} AlignmentCandidateRun
 * @property {Record<string, any>} canonical canonical Session projected by the alignment
 * @property {string} operation
 * @property {string} label
 * @property {Record<string, any> | null} alignmentResetBefore
 * @property {AlignmentResetReceipt | null | undefined} alignmentResetReceipt
 * @property {{ recordKey: string, reverseComplement: boolean }[]} orientations
 */

/**
 * What the alignment owner says of a plan that needs repair (the drawer's note and the notice): its kind, the plan's
 * group, and why (`reason`: error text parts, worded with `errorText` where they show, so a UI language change
 * rewords them, OV-3676; a failure's normalized parts, never its raw text, OV-3682).
 * @typedef {{ kind: 'reference' | 'targets', groupId: string, reason: readonly ErrorTextPart[] }} AlignmentRepairNote
 */

/**
 * The open review's draft, as the alignment owner keeps it: the helper's response and its binding, the direction
 * intent, the reference and the records the panel shows, the records that opened without a choice, and a repair
 * review's note (shown again with its drawing).
 * @typedef {{
 *   response: AlignmentResolution, binding: string, intent: DirectionIntent, reference: ReturnType<typeof referenceView>,
 *   rows: ReviewRow[], openedWithoutChoice: string[], repair?: AlignmentRepairNote
 * }} ReviewDraft
 */

/**
 * The ports and state that the alignment owner receives. Ports are function
 * types; the shapes of requests and helper payloads belong to their owners
 * (the committed request to Python, R7) and stay `Record<string, any>`.
 * @typedef {object} SimilarityAlignmentActionsOptions
 * @property {Pick<WebState, 'activeDrawing' | 'activeDrawingId' | 'featureCatalog' | 'linearRecordTranslations' | 'mode'
 *   | 'selectedOrthogroupId' | 'similarityAlignmentPlan' | 'similarityAlignmentResetReceipt'
 *   | 'sessionOperationAvailability'>} state
 *   the Web state members the alignment actions read and write: the shown drawing's alignment
 * @property {(drawingId: DrawingId, values: { similarityAlignmentPlan: null, similarityAlignmentResetReceipt: null }) => void}
 *   writeArtifactValues writes the artifact slot values of a drawing that is not shown (the History snapshot service's)
 * @property {(drawingId: DrawingId) => string | null} drawingNameOf a drawing's name as its tab shows it (the drawing
 *   bar's), null for one without a tab
 * @property {(groupId: string) => OrthogroupGroup | null} getOrthogroupById
 * @property {(group: OrthogroupGroup | string | null) => OrthogroupMember[]} getEnrichedOrthogroupMembers
 * @property {DrawnFeatureIdsOf} drawnFeatureIdsOf the drawn element IDs of an anchor's feature (the orthogroup owner's
 *   catalog row lookup), which bind a Result an older gbdraw drew to the plan's records
 * @property {{ readonly value: SelectedGroupDetail | null }} selectedOrthogroupDetail
 *   the orthogroup owner's detail of the drawer's selected group (OV-920)
 * @property {() => Record<string, any> | null} getCommittedRequest
 * @property {() => Record<string, any> | null} getCommittedSession
 * @property {(args: Record<string, any>) => Record<string, any>} projectCommittedAlignment
 * @property {(run: AlignmentCandidateRun) => Promise<Record<string, any>>} runRecordAlignment
 * @property {(() => void) | null} [cancelRunAnalysis]
 * @property {(operation: string, payload: AlignmentHelperPayload) => Promise<Record<string, any>>} runHelperOperation
 * @property {string} resolveOperation
 * @property {(() => SVGSVGElement | null) | null} [getCurrentSvg]
 * @property {((anchor: Record<string, any>) => any) | null} [previewCandidate]
 * @property {(() => void) | null} [clearCandidatePreview]
 * @property {((error: UserFacingError) => void) | null} [onError]
 */

/**
 * The orthogroup owner's detail of the drawer's selected group (OV-920): the
 * group, the id its controls pass, and its enriched members.
 * @typedef {object} SelectedGroupDetail
 * @property {NonNullable<ReturnType<SimilarityAlignmentActionsOptions['getOrthogroupById']>>} group
 * @property {unknown} id
 * @property {ReturnType<SimilarityAlignmentActionsOptions['getEnrichedOrthogroupMembers']>} members
 */

/**
 * One committed alignment baseline: the canonical Session that `projectCommittedAlignment`
 * returned, its render request, and the record translations it carries.
 * @typedef {object} AlignmentBaseline
 * @property {Record<string, any>} canonical
 * @property {any} request
 * @property {any} translations
 */

/**
 * What `captureArtifact` records to tell whether the sources of a draft changed: the drawing the
 * review belongs to (D-38: it shows and applies only there), the records, the Similarity Group,
 * the committed resources, the translations. Not the drawer's selected group, which a switch
 * moves to the arriving plan's (OV-381). Not the Result or the feature
 * catalog: a live setting change draws a new Result, and the automatic rerender a new catalog,
 * from the same sources (PD-OI-102, OV-1120). The resources object is the identity of those
 * sources: the rerender keeps it (`commitLiveSettingValues`), and a Generate, a Session load or
 * an Undo across one installs another, also from the same files (PD-OI-039). Every path that
 * changes the catalog's features is one of these.
 * @typedef {object} AlignmentArtifactStamp
 * @property {DrawingId} drawingId
 * @property {string} records
 * @property {string} group
 * @property {unknown} resources
 * @property {string} translations
 */

/**
 * The choices that review a committed plan again: each record but the reference, as the plan decided it.
 * @param {AlignmentPlan} plan
 * @param {Set<string>} [staleRecordKeys]
 * @returns {AlignmentChoice[]}
 */
const planChoices = (plan, staleRecordKeys = new Set()) => (
  plan.records
    .filter(({ status, recordKey }) => status !== 'reference' && !staleRecordKeys.has(recordKey))
    .map((decision) => ({
      recordKey: decision.recordKey,
      kind: decision.status === 'aligned' ? 'select' : 'skip',
      anchor: decision.status === 'aligned' ? decision.anchor : null
    }))
);

/**
 * OV-381: the drawer selects the group of `plan` (none for no plan or an unknown group); it writes only a change.
 * @param {Pick<WebState, 'selectedOrthogroupId'>} state
 * @param {(groupId: string) => OrthogroupGroup | null} getOrthogroupById
 * @param {{ groupId?: unknown } | null | undefined} plan
 */
const selectPlanGroup = (state, getOrthogroupById, plan) => {
  const groupId = String(plan?.groupId || '');
  if (groupId && groupId !== state.selectedOrthogroupId.value && getOrthogroupById(groupId)) {
    state.selectedOrthogroupId.value = groupId;
  }
};

/**
 * The plan clear of an edit to drawing `drawingId` (OV-3532): the shown drawing's goes
 * through `clearShownPlan`, which says why; a drawing not shown loses its plan and Reset
 * receipt in its artifact slot, and the other drawings keep theirs. Either ends the alignment work of that drawing
 * (`endWorkOf`): an open review of another drawing stays (D-38).
 * @param {Pick<WebState, 'activeDrawingId'>} state
 * @param {SimilarityAlignmentActionsOptions['writeArtifactValues']} writeArtifactValues
 * @param {(drawingId: DrawingId) => void} endWorkOf
 * @param {(reason: string) => boolean} clearShownPlan
 * @returns {(reason: string, drawingId: DrawingId) => boolean}
 */
const planClearOfDrawing = (state, writeArtifactValues, endWorkOf, clearShownPlan) => (reason, drawingId) => {
  if (drawingId === state.activeDrawingId.value) return clearShownPlan(reason);
  endWorkOf(drawingId);
  writeArtifactValues(drawingId, { similarityAlignmentPlan: null, similarityAlignmentResetReceipt: null });
  return false;
};

/**
 * Why the alignment work in flight holds Apply and a drawing switch: a review resolving, or an Apply or Reset applying
 * (D-40). The reason is `msg`-marked; the reader translates it.
 * @param {string} status The alignment owner's status.
 * @returns {{ status: 'busy', reason: string } | null}
 */
const alignmentWorkBusy = (status) => {
  if (status === 'resolving') return { status: 'busy', reason: msg('Resolving the current alignment.') };
  if (status === 'applying') return { status: 'busy', reason: msg('Applying the alignment plan.') };
  return null;
};

/**
 * Why Apply of a review cannot run now, or null when it can: the one predicate that Apply's disabled state, its reason
 * and Apply itself read, in this order. `reason` is the shown text; a review whose drawing is on its way out (a Load's
 * commit, `awayName` null) has none: it ends in the same task (OV-3618).
 * @typedef {{ status: 'busy', reason: string, busy: { status: 'busy', reason: string } }
 *   | { status: 'rejected' | 'stale', reason: string }} ApplyRefusal
 * @param {{
 *   blocked: { status: 'busy', reason: string } | null, away: boolean, awayName: () => string | null,
 *   reviewing: boolean, current: () => boolean, unresolved: number
 * }} facts the alignment work or run that blocks it (`actionBlock`), whether the review is another drawing's (D-39:
 *   Apply waits, with the review's choices, until its drawing is shown again), whether a review is open, whether the
 *   Result it opened on is still the shown one, and how many records still need a choice
 * @returns {ApplyRefusal | null}
 */
const applyRefusalOf = ({ blocked, away, awayName, reviewing, current, unresolved }) => {
  if (blocked) return { status: 'busy', reason: tm(blocked.reason), busy: blocked };
  if (away) {
    const name = awayName();
    return { status: 'rejected', reason: name === null ? '' : t('Show {name} to apply this alignment.', { name }) };
  }
  if (!reviewing) return { status: 'rejected', reason: t('Open an alignment review before applying.') };
  if (!current()) return { status: 'stale', reason: tm(ALIGNMENT_STALE_TEXT) };
  if (unresolved > 0) {
    return { status: 'rejected', reason: tn(unresolved, 'Choose a candidate or Skip for {count} record.',
      'Choose a candidate or Skip for {count} records.') };
  }
  return null;
};

/**
 * A reorder that keeps the same records keeps the plan and the translations, in the new order (a stable reorder).
 * @param {Pick<WebState, 'similarityAlignmentPlan' | 'linearRecordTranslations'>} state
 * @param {unknown} recordKeys
 */
const retainForStableReorder = (state, recordKeys) => {
  const orderedKeys = (Array.isArray(recordKeys) ? recordKeys : []).map(String);
  const plan = state.similarityAlignmentPlan.value;
  if (plan) {
    const decisions = new Map(plan.records.map((entry) => [entry.recordKey, entry]));
    if (orderedKeys.every((recordKey) => decisions.has(recordKey))) { // So each `get` below finds its decision.
      state.similarityAlignmentPlan.value = {
        ...cloneJson(plan),
        records: orderedKeys.map((recordKey) => cloneJson(/** @type {AlignmentPlanRecord} */ (decisions.get(recordKey))))
      };
    }
  }
  const translations = new Map(
    state.linearRecordTranslations.value.map((entry) => [entry?.recordKey, entry])
  );
  if (orderedKeys.every((recordKey) => translations.has(recordKey))) {
    state.linearRecordTranslations.value = orderedKeys.map(
      (recordKey) => cloneJson(translations.get(recordKey))
    );
  }
};

/**
 * The exact reference options of a group's enriched members, named by the committed request's record and feature names.
 * @param {{ records: Map<string, RecordNameEntry>, factsOf: (anchor: AnchorIdentity) => FeatureFacts | null | undefined }} names
 * @param {SelectedGroupDetail['members']} members
 */
const referenceOptionsOf = ({ records, factsOf }, members) => {
  // `filter(Boolean)` drops the members whose anchor does not resolve (the `null` results).
  const candidates = /** @type {{ anchor: ReturnType<typeof anchorFromSource>, canonicalKey: string, key: string, label: string, location: string }[]} */ (members.map((member) => {
    try {
      const anchor = anchorFromSource(member, 'Drawer reference');
      const record = shortRecordName(records.get(anchor.recordKey)) || t('Unavailable record');
      // The option's name and location read one value: the catalog row of the anchor, else the member's own.
      const facts = factsOf(anchor) || member;
      return {
        anchor,
        canonicalKey: `${anchor.recordKey}\0${anchor.biologicalFeatureId}`,
        key: anchorKey(anchor),
        label: `${record} · ${alignmentFeatureName(featureNameParts(anchor, facts)).name}`,
        location: sourceLocationText(facts)
      };
    } catch (_error) {
      return null;
    }
  }).filter(Boolean));
  const counts = new Map();
  candidates.forEach(({ canonicalKey }) => {
    counts.set(canonicalKey, (counts.get(canonicalKey) || 0) + 1);
  });
  const unique = candidates.filter(({ canonicalKey }) => counts.get(canonicalKey) === 1);
  // Two features with the same record and name (inparalogs) also show their location.
  const labels = new Map();
  unique.forEach(({ label }) => labels.set(label, (labels.get(label) || 0) + 1));
  return unique.map(({ canonicalKey: _canonicalKey, location, ...candidate }) => (
    labels.get(candidate.label) > 1 ? { ...candidate, label: `${candidate.label} · ${location}` } : candidate
  ));
};

/**
 * @param {SimilarityAlignmentActionsOptions} options
 */
export const createSimilarityAlignmentActions = ({
  state,
  writeArtifactValues,
  drawingNameOf,
  getOrthogroupById,
  getEnrichedOrthogroupMembers,
  drawnFeatureIdsOf,
  selectedOrthogroupDetail,
  getCommittedRequest,
  getCommittedSession,
  projectCommittedAlignment,
  runRecordAlignment,
  cancelRunAnalysis = null,
  runHelperOperation,
  resolveOperation,
  getCurrentSvg = null,
  previewCandidate = null,
  clearCandidatePreview = null,
  onError = null
}) => {
  // The cards of the shown Linear drawing, and those it draws; none when
  // another drawing is shown. Resolved at each read.
  const shownLinearCards = () => {
    const drawing = state.activeDrawing();
    return drawing.mode === 'linear' ? drawing.linearSeqs : [];
  };
  if (
    !state
    || typeof writeArtifactValues !== 'function'
    || typeof drawingNameOf !== 'function'
    || typeof getOrthogroupById !== 'function'
    || typeof getEnrichedOrthogroupMembers !== 'function'
    || typeof drawnFeatureIdsOf !== 'function'
    || !selectedOrthogroupDetail
    || typeof getCommittedRequest !== 'function'
    || typeof getCommittedSession !== 'function'
    || typeof projectCommittedAlignment !== 'function'
    || typeof runRecordAlignment !== 'function'
    || typeof runHelperOperation !== 'function'
    || typeof resolveOperation !== 'string'
    || !resolveOperation
  ) throw new Error('Similarity alignment actions require their current artifact owners.');

  // The open review's draft (`ReviewDraft`); window.Vue is untyped here, so a read that needs a field names the type.
  const draft = ref(null);
  const status = ref('idle');
  // The work in flight and why it holds Apply, Generate, a drawing switch and a list step's Undo or Redo: one
  // derivation (`alignmentWorkBusy`). Every write of `actionId` that makes work in flight stale sets `status` (start,
  // endWork, resetAlignment): a stale return leaves the status to the newer work (OV-3619).
  const working = computed(() => alignmentWorkBusy(status.value));
  const busy = computed(() => working.value !== null);
  // Why no alignment can start or apply now: the work in flight, or a run (a Generate, a Rotate, a Session Save or
  // Load) that would replace the Result the alignment reads. The one predicate that Align, Review, Apply and Reset
  // refuse by and whose reason their disabled controls show.
  const actionBlock = computed(() => working.value || state.sessionOperationAvailability('not-during-run'));
  const error = ref(null);
  const summary = ref(null);
  // A "cleared" notice holds only while no plan is active, so an Undo that
  // restores the plan also retires it (OV-382). The notice is worded where it
  // shows, so a UI language change rewords it (OV-3676).
  const noticeState = ref({ text: /** @type {Wording | null} */ (null), whileNoPlan: false });
  const notice = computed(() => {
    const { text, whileNoPlan } = noticeState.value;
    return !text || (whileNoPlan && state.similarityAlignmentPlan.value) ? '' : text();
  });
  const repair = ref(/** @type {AlignmentRepairNote | null} */ (null));
  // The user's drawer reference pick and the committed plan it was made
  // against. A new plan (Apply, Session load, Undo) drops the pick (OV-381).
  const drawerReferencePick = ref(/** @type {{ key: string, plan: unknown } | null} */ (null));
  const resetDialogOpen = ref(false);
  const automaticApply = ref(false);
  const resetScope = ref('positions');
  let actionId = 0;
  /** @type {AlignmentHelperRequest | null} */
  let activeRequest = null;
  /** @type {Promise<Record<string, any>> | null} */
  let activeApply = null;
  /** @type {AlignmentBaseline | null} */
  let activeBaseline = null;
  /** @type {Map<string, FeatureFacts>} */
  let displayFacts = new Map();
  /** @type {Map<string, RecordNameEntry>} */
  let recordLabels = new Map();
  /** @type {AlignmentArtifactStamp | null} */
  let artifactStamp = null;
  let materializedRecordDrag = false;
  /** @type {AlignmentBaseline | null} */
  let pendingRecordDragBaseline = null;

  /**
   * @param {unknown} value
   * @param {boolean} [notify]
   */
  const publishError = (value, notify = true) => {
    // The value is always truthy (`value || { code: 'UNKNOWN' }`), and only a falsy value normalizes to null.
    const normalized = /** @type {UserFacingError} */ (
      normalizeUserFacingError(value || { code: 'UNKNOWN' }, { operation: 'align', stage: 'helper' })
    );
    error.value = normalized;
    if (notify && typeof onError === 'function') onError(normalized);
    return normalized;
  };

  const clearDraft = () => {
    draft.value = null;
    activeRequest = null;
    displayFacts = new Map();
    recordLabels = new Map();
    if (typeof clearCandidatePreview === 'function') clearCandidatePreview();
    // The review's drawing goes last: the review's takeover ends as the draft goes (a sync watcher of the dialog) and
    // reads it (`workDrawingId`).
    artifactStamp = null;
  };

  const currentRequest = () => getCommittedRequest();
  /** @param {string} groupId */
  const captureArtifact = (groupId) => ({
    drawingId: state.activeDrawingId.value,
    records: JSON.stringify(currentRequest()?.records || []),
    group: JSON.stringify(getOrthogroupById(groupId)),
    resources: getCommittedSession()?.resources,
    translations: JSON.stringify(state.linearRecordTranslations.value)
  });
  const artifactIsCurrent = () => {
    if (!artifactStamp || !activeRequest) return false;
    const current = captureArtifact(activeRequest.groupId);
    return current.drawingId === artifactStamp.drawingId
      && current.records === artifactStamp.records
      && current.group === artifactStamp.group
      && current.resources === artifactStamp.resources
      && current.translations === artifactStamp.translations;
  };
  // The review's Result is no longer the shown one (a Generate, an Undo, a Load): Apply is disabled with this reason
  // (`refuseApply`), and an Apply that still reaches the check ends the review with the same words.
  const rejectStaleDraft = () => {
    clearDraft();
    activeBaseline = null;
    status.value = 'idle';
    publishError(diagnosticError('ALIGNMENT_STALE', {}, { operation: 'align', stage: 'helper' }));
    return { status: 'stale' };
  };

  const currentRecordKeys = () => (
    // The same committed request: its `records` was just checked to be an array.
    (Array.isArray(currentRequest()?.records) ? /** @type {Record<string, any>} */ (currentRequest()).records : [])
      .map((/** @type {{ recordKey?: unknown }} */ { recordKey }) => String(recordKey || ''))
      .filter(Boolean)
  );

  const currentSvg = () => (
    typeof getCurrentSvg === 'function' ? getCurrentSvg() : null
  );

  /**
   * @param {string[]} recordKeys
   * @param {{ records?: unknown } | null} [plan]
   */
  const materializedTranslations = (recordKeys, plan = null) => {
    const base = replacementTranslations(state, recordKeys);
    const svg = currentSvg();
    return svg ? materializeRecordTranslations(svg, base, recordKeys, plan, drawnFeatureIdsOf) : base;
  };

  // `drafted`: the translations a draft's baseline materialized, kept as they are. `fromResult`: read the translations
  // off the shown Result; false keeps the committed ones (a reply without geometry reads none).
  /** @param {{ materializePlan?: boolean, drafted?: unknown, fromResult?: boolean }} [options] */
  const baseline = ({ materializePlan = false, drafted = null, fromResult = materializePlan } = {}) => {
    const canonical = getCommittedSession();
    const request = cloneJson(canonical?.renderRequest);
    if (!request) throw new Error('Generate a Linear diagram before aligning.');
    const recordKeys = request.records.map((/** @type {CommittedRecord} */ { recordKey }) => recordKey);
    const translations = drafted ? cloneJson(drafted)
      : fromResult
        ? materializedTranslations(recordKeys, request.layout?.similarityAlignment)
        : cloneJson(request.layout?.recordTranslations || replacementTranslations(state, recordKeys));
    const orientations = request.records.map((/** @type {CommittedRecord} */ record) => ({ recordKey: record.recordKey,
      reverseComplement: baseReverseComplement(record) }));
    const materialized = projectCommittedAlignment({ committed: canonical,
      plan: materializePlan ? null : request.layout?.similarityAlignment,
      translations, orientations, starts: [] });
    return { canonical: materialized, request: materialized.renderRequest, translations };
  };

  // The draft's baseline on the committed Session as it is now. The stamp keeps its records and
  // translations; a live setting that the automatic rerender committed during the review is
  // in the rest of that Session, so the helper, Apply and the Reset receipt read it (PD-OI-102,
  // OV-1120). Only an open draft calls it, which has its baseline (see `applyPlan`).
  const rebaseDraftBaseline = () => {
    activeBaseline = baseline({ materializePlan: true,
      drafted: /** @type {AlignmentBaseline} */ (activeBaseline).translations });
  };

  /** @param {AlignmentBaseline | null | undefined} value */
  const installBaseState = (value) => {
    if (!value) return;
    state.linearRecordTranslations.value = cloneJson(value.translations);
  };

  /**
   * @param {Wording | null} message None when null.
   * @param {boolean} [whileNoPlan]
   */
  const publishNotice = (message, whileNoPlan = false) => {
    noticeState.value = { text: message, whileNoPlan };
  };

  /**
   * The summary and the repair give way to `message` (none when null).
   * @param {Wording | null} message
   * @param {boolean} [whileNoPlan]
   */
  const replaceSummary = (message, whileNoPlan = false) => {
    summary.value = null;
    repair.value = null;
    publishNotice(message, whileNoPlan);
  };
  /** @param {string} reason A `msg`-marked English clause; the caller marks it. */
  const announceClearedPlan = (reason) => replaceSummary(() => t('Alignment cleared: {reason}', { reason: tm(reason) }), true);

  // The drawing the alignment work belongs to: an open review's (or a starting one's) drawing, which it shows and
  // applies on only (D-38); without one, an operation in flight runs on the shown drawing.
  /** @returns {DrawingId} */
  const workDrawingId = () => artifactStamp?.drawingId ?? state.activeDrawingId.value;
  // The review and the operation in flight end; a late completion is stale.
  const endWork = () => {
    if (activeApply && typeof cancelRunAnalysis === 'function') cancelRunAnalysis();
    actionId += 1;
    clearDraft();
    status.value = 'idle';
    activeBaseline = null;
  };
  /** @param {DrawingId} drawingId An edit of this drawing ends its alignment work, and only its. */
  const endWorkOf = (drawingId) => {
    if (workDrawingId() === drawingId) endWork();
  };
  // Whether the alignment work belongs to the shown drawing: Apply, a repair and a stale mark act only then (D-38,
  // D-39); work on the shown drawing never ends, replaces or rewrites another drawing's review.
  const workIsShown = () => workDrawingId() === state.activeDrawingId.value;

  /** @param {AlignmentRepairNote} note The shown drawing's plan needs repair: the drawer's note and the notice. */
  const showRepair = (note) => {
    repair.value = deepFreeze(note);
    publishNotice(() => t('Alignment needs repair: {reason}', { reason: errorText(note.reason) }));
  };

  /** @param {string} reason A `msg`-marked English clause; the caller marks it. */
  const clearCommittedPlan = (reason) => {
    const hadPlan = Boolean(state.similarityAlignmentPlan.value);
    endWorkOf(state.activeDrawingId.value);
    state.similarityAlignmentResetReceipt.value = null;
    resetDialogOpen.value = false;
    if (!hadPlan) return false;
    state.similarityAlignmentPlan.value = null;
    announceClearedPlan(reason);
    return true;
  };

  /**
   * Another record placement committed a step that holds no plan (Align at
   * feature, PD-OI-028 manual record movement): forget the draft and say why.
   * @param {string} reason A `msg`-marked English clause; the caller marks it.
   */
  const notePlanReplaced = (reason) => {
    clearCommittedPlan(reason);
    announceClearedPlan(reason);
  };

  /** @returns {AlignmentChoice[]} */
  const rowChoices = () => (draft.value?.rows || []).filter((/** @type {ReviewRow} */ row) => row.choice
    && (row.choice.kind === 'select' || row.candidates.length > 0)).map((/** @type {ReviewRow & { choice: NonNullable<ReviewRow['choice']> }} */ row) => ({
    recordKey: row.recordKey, kind: row.choice.kind,
    anchor: row.choice.kind === 'select'
      ? row.candidates.find(({ key }) => key === row.choice.candidateKey)?.anchor : null
  }));
  /**
   * @param {AlignmentResolution} [response]
   * @param {AlignmentChoice[]} [choices]
   */
  const projectDraft = (response = draft.value?.response, choices = rowChoices()) => (
    projectSimilarityAlignmentDirections({ resolution: response,
      // The fallback is read only without a draft, where the response has its projection (`installReviewDraft`).
      expectedBinding: draft.value?.binding || response.projection.binding,
      intent: draft.value?.intent || { mode: 'keep' }, choices })
  );
  // The draft as the review opens with it. The records without a choice then are a fact of
  // the draft: they keep their section while the user chooses.
  /**
   * @param {AlignmentResolution} response
   * @param {AlignmentHelperRequest} request
   * @param {ReviewRow[]} [rows]
   * @param {Pick<ReviewDraft, 'repair'>} [extra] A repair review's note
   */
  const installReviewDraft = (response, request,
    rows = reviewRows(response, request, displayFacts, recordLabels), extra = {}) => {
    draft.value = deepFreeze({ response, binding: response.projection.binding,
      intent: { mode: 'keep' },
      reference: referenceView(response, request, displayFacts, recordLabels),
      rows, openedWithoutChoice: recordsNeedingChoice(rows), ...extra });
    status.value = 'reviewing';
  };

  /**
   * @param {{
   *   canonical: Record<string, any>,
   *   label: string,
   *   alignmentResetBefore?: Record<string, any> | null,
   *   alignmentResetReceipt?: AlignmentResetReceipt | null
   * }} options
   */
  const runAlignmentCandidate = async ({ canonical, label, alignmentResetBefore = null,
    alignmentResetReceipt = undefined }) => {
    // Both callers ran `baseline()` first, which throws when no render request is committed.
    const beforeRecords = new Map(/** @type {Record<string, any>} */ (currentRequest()).records.map((/** @type {CommittedRecord} */ record) => [record.recordKey, record]));
    const changed = canonical.renderRequest.records.filter((/** @type {CommittedRecord} */ record) => (
      baseReverseComplement(record) !== baseReverseComplement(beforeRecords.get(record.recordKey))
    )).map((/** @type {CommittedRecord} */ record) => ({recordKey: record.recordKey, reverseComplement: baseReverseComplement(record)}));
    // R13 port: the root commits `orientations` to the record display intent.
    return runRecordAlignment({ canonical, operation: 'align', label, alignmentResetBefore, alignmentResetReceipt,
      orientations: changed });
  };

  /**
   * @param {AlignmentResolution} response
   * @param {number} expectedActionId
   * @param {ProjectedDirections} projected
   */
  const applyPlan = async (response, expectedActionId, projected) => {
    if (expectedActionId !== actionId) return { status: 'stale' };
    if (!artifactIsCurrent()) return rejectStaleDraft();
    if (!projected.selectionComplete || !projected.geometryValidated) {
      throw diagnosticError('ALIGNMENT_NOT_VALIDATED', {}, { operation: 'align', stage: 'helper' });
    }
    rebaseDraftBaseline();
    const orientations = projected.records.map(({ recordKey, afterReverseComplement }) => ({
      recordKey, reverseComplement: afterReverseComplement }));
    // An applying draft has its baseline: `start` and `prepareStaleTargetRepair` set it with
    // `activeRequest`, and every clear of one is followed by a stale `actionId`, checked above.
    const canonical = projectCommittedAlignment({
      committed: /** @type {AlignmentBaseline} */ (activeBaseline).canonical,
      plan: response.plan, orientations, starts: [],
      translations: projected.records.map(({ recordKey, translation }) => ({recordKey, ...translation})) });
    const promise = runAlignmentCandidate({canonical, label: msg('Align Similarity Group'),
      alignmentResetBefore: /** @type {AlignmentBaseline} */ (activeBaseline).canonical});
    activeApply = promise;
    let outcome;
    try { outcome = await promise; }
    catch (cause) { outcome = cause?.canceled === true ? {status:'canceled'} : {status:'error', error:cause}; }
    finally { if (activeApply === promise) activeApply = null; }
    if (expectedActionId !== actionId) return {status:'stale'};
    if (outcome?.status === 'ok') {
      // A resolved response always has its plan (`validateSimilarityAlignmentResolution`).
      summary.value = successfulSummary(/** @type {AlignmentPlan} */ (response.plan), projected.records.filter(record => (
        record.beforeReverseComplement !== record.afterReverseComplement)).length);
      repair.value = null; publishNotice(null); activeBaseline = null;
      clearDraft(); error.value = null; status.value = 'idle';
      return {status:'ok'};
    }
    status.value = 'reviewing';
    // A run refused while a Generate runs (`busy`) is no failure: it publishes no error.
    if (['busy', 'canceled', 'stale', 'superseded'].includes(outcome?.status)) return outcome;
    const cause = publishError(outcome?.error);
    return { status: 'error', error: cause, recovery: outcome?.recovery };
  };

  /**
   * @param {AlignmentHelperRequest} request
   * @param {number} expectedActionId
   * @param {string} mode
   */
  const resolveRequest = async (request, expectedActionId, mode) => {
    let response;
    try {
      // `start` sets the baseline right before it resolves; nothing clears it in between.
      const helper = await runHelperOperation(resolveOperation, { request,
        projection: { canonicalRequest: /** @type {AlignmentBaseline} */ (activeBaseline).request,
          orientations: Object.fromEntries(
            request.records.map(record => [record.recordKey, baseReverseComplement(record)])) },
        ...stagedResourcesOf(/** @type {AlignmentBaseline} */ (activeBaseline).canonical) });
      if (expectedActionId !== actionId) return { status: 'stale' };
      response = validateSimilarityAlignmentResolution(helper?.result, request);
      if (!artifactIsCurrent()) return rejectStaleDraft();
    } catch (cause) {
      if (expectedActionId !== actionId) return { status: 'stale' };
      clearDraft();
      activeBaseline = null;
      status.value = 'idle';
      if (cause?.canceled === true) return { status: 'canceled' };
      return { status: 'error', error: publishError(cause) };
    }
    activeRequest = request;
    error.value = null;
    // A resolved one-click Align applies without a review: none is shown unless it fails.
    automaticApply.value = mode === 'align' && response.status === 'resolved';
    installReviewDraft(response, request);
    if (automaticApply.value) {
      status.value = 'applying';
      // The draft was just installed from this response, so the binding matches and the projection is never stale.
      try { return await applyPlan(response, expectedActionId, /** @type {ProjectedDirections} */ (projectDraft(response, []))); }
      finally { automaticApply.value = false; }
    }
    return { status: 'reviewing' };
  };

  /** @param {AlignmentStartOptions} options */
  const start = async ({ groupId, reference, source, mode = 'align' }) => {
    // Before the resolve: a run refuses an ambiguous group as it refuses a resolved one.
    const blocked = actionBlock.value;
    if (blocked) return blocked;
    const id = String(groupId || '').trim();
    if (!reference) {
      publishError(source === 'drawer'
        ? new Error('Select an exact reference feature before aligning this Similarity Group.')
        : diagnosticError('ALIGNMENT_REFERENCE', {}, { operation: 'align', stage: 'helper' }));
      return { status: 'rejected' };
    }
    const expectedActionId = ++actionId;
    clearDraft();
    error.value = null;
    status.value = 'resolving';
    try {
      const group = getOrthogroupById(id);
      if (!group) throw diagnosticError('ALIGNMENT_GROUP_MISSING', {}, { operation: 'align', stage: 'helper' });
      activeBaseline = baseline({ materializePlan: true });
      const members = getEnrichedOrthogroupMembers(group);
      const request = buildHelperRequest({
        group, members, reference,
        request: activeBaseline.request,
        choices: []
      });
      setReviewNames(request, members, activeBaseline.request);
      activeRequest = request;
      artifactStamp = captureArtifact(request.groupId);
      // Awaited, so a failure of the automatic Apply reaches the catch below (OV-3849).
      return await resolveRequest(request, expectedActionId, mode);
    } catch (cause) {
      if (expectedActionId !== actionId) return { status: 'stale' };
      clearDraft();
      status.value = 'idle';
      activeBaseline = null;
      publishError(cause);
      return { status: 'rejected' };
    }
  };

  /**
   * @param {string} recordKey
   * @param {{ kind: string, anchor?: unknown }} update
   */
  const editRow = (recordKey, update) => {
    if (!activeRequest || !draft.value || status.value !== 'reviewing') {
      return { status: 'rejected' };
    }
    /** @type {ReviewRow | undefined} */
    const row = draft.value.rows.find((/** @type {ReviewRow} */ entry) => entry.recordKey === recordKey);
    if (!row) return { status: 'rejected' };
    let next = row;
    if (update.kind === 'select') {
      const selectedAnchor = validateAnchor(update.anchor, 'Selected alignment candidate');
      const candidate = row.candidates.find(({ anchor }) => sameJson(anchor, selectedAnchor));
      if (!candidate) return { status: 'rejected' };
      next = { ...row, choice: { kind: 'select', candidateKey: candidate.key },
        reason: 'user_selected',
        unchanged: false, repairRequired: false };
    } else if (update.kind === 'skip') {
      if (!row.candidates.length) return { status: 'rejected' };
      next = { ...row, choice: { kind: 'skip', candidateKey: null },
        reason: 'skipped_by_user',
        unchanged: true, repairRequired: false };
    } else return { status: 'rejected' };
    draft.value = deepFreeze({
      ...draft.value,
      rows: draft.value.rows.map((/** @type {ReviewRow} */ entry) => entry === row ? next : entry)
    });
    error.value = null;
    return { status: 'selected' };
  };

  const applyDraft = async () => {
    const refusal = refuseApply();
    if (refusal?.status === 'stale') return rejectStaleDraft();
    // `refuseApply` refuses a review without its request; the second test narrows the type.
    if (refusal || !activeRequest) return refusal?.status === 'busy' ? refusal.busy : { status: 'rejected' };
    const expectedActionId = actionId;
    const choices = rowChoices();
    const request = deepFreeze({ ...cloneJson(activeRequest), choices });
    // The draft's own response and binding, so the projection is never stale.
    const preview = /** @type {ProjectedDirections} */ (projectDraft());
    const orientations = Object.fromEntries(preview.records.map(record => [record.recordKey, record.afterReverseComplement]));
    status.value = 'applying';
    try {
      rebaseDraftBaseline();
      // An open draft (`activeRequest`, checked above) always has its baseline (see `applyPlan`).
      const helper = await runHelperOperation(resolveOperation, { request,
        projection: { canonicalRequest: /** @type {AlignmentBaseline} */ (activeBaseline).request, orientations },
        ...stagedResourcesOf(/** @type {AlignmentBaseline} */ (activeBaseline).canonical) });
      if (expectedActionId !== actionId) return { status: 'stale' };
      const response = validateSimilarityAlignmentResolution(helper?.result, request);
      if (!artifactIsCurrent()) return rejectStaleDraft();
      const final = projectDraft(response, choices);
      if (final.status === 'stale') return rejectStaleDraft();
      if (!final.selectionComplete || response.status !== 'resolved' || !response.plan) {
        throw new Error('The resolver did not resolve every record. Review the choices and retry.');
      }
      if (final.signature !== preview.signature || !final.geometryValidated) {
        draft.value = deepFreeze({ ...draft.value, response });
        status.value = 'reviewing';
        publishError(new Error('Validated directions or reference placement changed. Review the updated preview and Apply again.'));
        return {status:'reviewing'};
      }
      return await applyPlan(response, expectedActionId, final);
    } catch (cause) {
      if (expectedActionId !== actionId) return { status: 'stale' };
      status.value = 'reviewing';
      if (cause?.canceled === true) return { status: 'canceled' };
      return { status: 'error', error: publishError(cause) };
    }
  };

  // Cancel, the close button and Escape, wherever the review is shown: it changes no drawing.
  const cancel = () => {
    endWork();
    error.value = null;
    return { status: 'canceled' };
  };
  // A removed drawing (Delete, its Redo, the Undo of New or Duplicate) takes its review with it, as Cancel ends it; an
  // Undo of the removal brings the drawing back without the review.
  /** @param {DrawingId} drawingId */
  const endReviewOf = (drawingId) => {
    if (artifactStamp?.drawingId === drawingId) cancel();
  };
  // A Load's commit: the review of a drawing it did not keep ends with it (`endReviewOf`); a Load that keeps the
  // review's drawing ID keeps the review (PD-OI-039 r5, OV-3618).
  /** @param {readonly DrawingId[]} drawingIds The drawings the store holds now. */
  const endReviewOutside = (drawingIds) => {
    if (artifactStamp && !drawingIds.includes(artifactStamp.drawingId)) endReviewOf(artifactStamp.drawingId);
  };

  // A drawing switch, after the departing drawing's transient UI was reset:
  // the summary, the notice and the repair were the departing drawing's
  // (OV-3532). An open review stays with its own drawing (D-38, PD-OI-039): it
  // shows and applies only there (`artifactIsCurrent`). The arriving drawing's
  // plan, installed with its artifact slot, selects its group here: no watcher
  // writes state on a switch, and a Duplicate's plan is its source's object.
  // A repair review's note is its drawing's: it shows again with that drawing, so a Cancel there leaves it, as without
  // a switch.
  const arriveAtDrawing = () => {
    replaceSummary(null);
    const reviewRepair = /** @type {ReviewDraft | null} */ (draft.value)?.repair;
    if (reviewRepair && workIsShown()) showRepair(reviewRepair);
    selectPlanGroup(state, getOrthogroupById, state.similarityAlignmentPlan.value);
  };

  // Record and feature names of the committed request, shared by the drawer
  // reference options and the Reset preview; record keys and hashes stay binding-only.
  const committedNames = computed(() => {
    const request = currentRequest();
    const catalog = state.featureCatalog.value;
    return {
      records: recordNames({ recordKeys: (request?.records || []).map((/** @type {CommittedRecord} */ { recordKey }) => recordKey),
        request, linearSeqs: shownLinearCards(), catalog }),
      factsOf: catalogNameIndex(catalog).featureOf
    };
  });

  // OV-920: the options of the drawer's selected group, from the members the
  // orthogroup owner enriched for its detail; every render reads them.
  /** @type {{ readonly value: { groupId: string, options: ReturnType<typeof referenceOptionsOf> } }} */
  const selectedGroupOptions = computed(() => {
    const detail = selectedOrthogroupDetail.value;
    const groupId = String(detail?.id || '').trim();
    const group = getOrthogroupById(groupId);
    if (!detail || !group) return { groupId, options: [] };
    // The drawer's controls name the group by `id`, as `drawerReferenceOptions` reads it.
    return {
      groupId,
      options: referenceOptionsOf(committedNames.value, group === detail.group ? detail.members : getEnrichedOrthogroupMembers(group))
    };
  });

  /** @param {unknown} groupId @returns {ReturnType<typeof referenceOptionsOf>} */
  const drawerReferenceOptions = (groupId) => {
    const id = String(groupId || '').trim();
    const selected = selectedGroupOptions.value;
    if (selected.groupId && selected.groupId === id) return selected.options;
    const group = getOrthogroupById(id);
    if (!group) return [];
    return referenceOptionsOf(committedNames.value, getEnrichedOrthogroupMembers(group));
  };

  // OV-381: a new plan (Apply, Session load, Undo) selects its own group in the
  // drawer, whichever group was selected or saved before, so the drawer can
  // offer the plan's reference below; a drawing switch selects it too
  // (`arriveAtDrawing`), so the watcher finds it selected.
  watch(() => state.similarityAlignmentPlan.value, (/** @type {{ groupId?: unknown } | null | undefined} */ plan) => (
    selectPlanGroup(state, getOrthogroupById, plan)));

  // OV-381: until the user picks, the drawer offers the committed plan's exact
  // reference (from a popup Align or a loaded Session), never a stale one.
  const drawerReferenceKey = computed(() => {
    const plan = state.similarityAlignmentPlan.value;
    const pick = drawerReferencePick.value;
    if (pick && pick.plan === plan) return pick.key;
    return plan?.reference && !repair.value ? anchorKey(plan.reference) : '';
  });

  /** @param {ReturnType<typeof referenceOptionsOf>} options */
  const pickedReference = (options) => (
    options.find(({ key }) => key === drawerReferenceKey.value)?.anchor || null
  );
  /** @param {unknown} groupId */
  const selectedDrawerReference = (groupId) => pickedReference(drawerReferenceOptions(groupId));

  /** @param {ReturnType<typeof referenceOptionsOf>} options */
  const disabledReasonOf = (options) => {
    // The alignment work in flight, in the drawer's words, or the run's reason.
    const blocked = actionBlock.value;
    if (blocked) return busy.value ? t('Wait for the current alignment operation to finish.') : tm(blocked.reason);
    if (!options.length) return t('No exact reference features are available for this group.');
    if (!pickedReference(options)) {
      return t('Select an exact reference record and feature before aligning.');
    }
    return '';
  };
  /** @param {unknown} groupId */
  const drawerDisabledReason = (groupId) => disabledReasonOf(drawerReferenceOptions(groupId));

  // What the drawer shows for its selected group: one value per change of the
  // group, its members, the picked reference, or the operation status.
  const drawer = computed(() => {
    const { groupId, options } = selectedGroupOptions.value;
    return { groupId, options, disabledReason: disabledReasonOf(options) };
  });

  const activePlanInspector = computed(() => {
    try {
      return inspectActivePlan(state.similarityAlignmentPlan.value, { linearSeqs: shownLinearCards(),
        catalog: state.featureCatalog.value, request: currentRequest() });
    } catch (_error) {
      return null;
    }
  });

  const resetPreview = computed(() => resetPreviewView({ receipt: state.similarityAlignmentResetReceipt.value,
    // The committed render request (Python's, R7).
    request: /** @type {Parameters<typeof resetPreviewView>[0]['request']} */ (currentRequest()),
    names: committedNames.value.records }));
  /** @param {string} [scope] */
  const resetAlignment = async (scope = 'positions') => {
    if (!state.similarityAlignmentPlan.value) return {status:'noop'};
    if (!['positions', 'positions-and-directions'].includes(scope)) return {status:'rejected'};
    if (scope === 'positions-and-directions' && resetPreview.value.disabledReason) return {status:'rejected'};
    const blocked = actionBlock.value;
    if (blocked) return blocked;
    const expectedActionId = ++actionId;
    status.value = 'applying';
    let promise;
    try {
      const current = baseline();
      const receipt = await validateSimilarityAlignmentResetReceipt(state.similarityAlignmentResetReceipt.value,
        current.canonical);
      // `resetPreview` rejects the directions scope above unless the receipt is set.
      const placement = restoredPlacement({ translations: current.translations, records: current.request.records,
        receipt, scope });
      const { orientations } = placement;
      let { translations } = placement;
      if (placement.directionsChange) {
        /** @type {AlignmentPlan} */
        const plan = current.request.layout.similarityAlignment;
        const members = resetSourceMembers(plan, catalogNameIndex(state.featureCatalog.value).rows);
        const request = buildHelperRequest({group:{id:plan.groupId}, members,
          reference:plan.reference, request:current.request, choices:planChoices(plan)});
        const vector = Object.fromEntries(orientations.map(direction => [direction.recordKey,direction.reverseComplement]));
        const helper = await runHelperOperation(resolveOperation, {request,
          projection:{canonicalRequest:current.request,orientations:vector},...stagedResourcesOf(current.canonical)});
        if (expectedActionId !== actionId) return {status:'stale'};
        translations = restoredAxisTranslations({ translations, vector,
          projection: validateSimilarityAlignmentResolution(helper?.result,request).projection });
      }
      const canonical = projectCommittedAlignment({committed: current.canonical, plan:null, translations, orientations, starts: []});
      promise = runAlignmentCandidate({canonical, label: scope === 'positions'
        ? msg('Reset alignment positions') : msg('Reset alignment positions and directions'), alignmentResetReceipt:null});
      activeApply = promise;
      const outcome = await promise;
      if (expectedActionId !== actionId) return {status:'stale'};
      if (outcome?.status === 'ok') {
        clearDraft(); resetDialogOpen.value = false;
        error.value = null;
        replaceSummary(() => (scope === 'positions' ? t('Alignment reset: record positions restored; record directions unchanged.')
          : t('Alignment reset: record positions and directions restored to before the latest Align.')));
      } else if (!['busy', 'canceled', 'stale', 'superseded'].includes(outcome?.status)) publishError(outcome?.error);
      return outcome;
    } catch (cause) {
      if (cause?.canceled === true) return { status: 'canceled' };
      if (expectedActionId !== actionId) return { status: 'stale' };
      return { status: 'error', error: publishError(cause) };
    }
    finally { if (activeApply === promise) activeApply = null; if (expectedActionId === actionId) status.value = 'idle'; }
  };

  /**
   * @param {AlignmentHelperRequest} request
   * @param {OrthogroupMemberFacts[]} members
   * @param {CommittedAlignmentRequest} canonicalRequest
   */
  const setReviewNames = (request, members, canonicalRequest) => {
    displayFacts = new Map(members.flatMap((member) => {
      try { return [[anchorKey(anchorFromSource(member, 'Alignment member')), member]]; } catch (_error) { return []; }
    }));
    recordLabels = recordNames({ recordKeys: request.records.map(({ recordKey }) => recordKey),
      request: canonicalRequest, linearSeqs: shownLinearCards(), catalog: state.featureCatalog.value });
  };

  // The shown drawing's plan has a stale reference: its own review ends, another drawing's stays.
  /** @param {readonly ErrorTextPart[]} reason */
  const markStaleReference = (reason) => {
    if (workIsShown()) {
      clearDraft();
      status.value = 'idle';
    }
    showRepair({ kind: 'reference', groupId: state.similarityAlignmentPlan.value?.groupId || '', reason });
    return { status: 'blocked', reason: 'stale-reference' };
  };
  /**
   * The reason of a reference that a failure made unusable: what failed, then the failure's normalized parts (OV-3682).
   * @param {unknown} cause
   * @param {{ operation: string, stage: string }} where
   * @returns {ErrorTextPart[]}
   */
  const unusableReference = (cause, where) => [{ text: msg('The exact reference is no longer available.') },
    ...normalizeCaughtError(cause, where).summaryParts];

  /**
   * The shown drawing's plan has stale targets: its repair review opens. While another drawing's review is open, that
   * review stays and this Generate draws nothing: the note says the plan needs repair, as after a Cancel of its review,
   * and the next Generate opens the review (D-40).
   * @param {AlignmentPlan} plan
   * @param {AlignmentHelperRequest} request
   * @param {OrthogroupMemberFacts[]} members
   * @param {Set<string>} staleRecordKeys
   * @param {number} expectedActionId
   */
  const prepareStaleTargetRepair = async (
    plan,
    request,
    members,
    staleRecordKeys,
    expectedActionId
  ) => {
    /** @type {AlignmentRepairNote} */
    const note = { kind: 'targets', groupId: plan.groupId,
      reason: [{ text: msg('One or more saved target anchors are no longer usable. Select or Skip each target.') }] };
    if (!workIsShown()) {
      // The repair review opens after the open review ends: the notice says so, and names that review's drawing.
      repair.value = deepFreeze(note);
      const name = drawingNameOf(workDrawingId()) ?? '';
      publishNotice(() => t('Finish or cancel the alignment review in {name}, then Generate this drawing again.', { name }));
      return { status: 'blocked', reason: 'stale-target' };
    }
    setReviewNames(request, members, currentRequest());
    const repairRequest = deepFreeze({
      ...cloneJson(request),
      choices: planChoices(plan, staleRecordKeys)
    });
    let response;
    activeBaseline = repairBaseline(baseline);
    try {
      const helper = await runHelperOperation(resolveOperation, { request: repairRequest,
        projection:{canonicalRequest:activeBaseline.request, orientations:null}, ...stagedResourcesOf(activeBaseline.canonical) });
      if (expectedActionId !== actionId) return { status: 'stale' };
      response = validateSimilarityAlignmentResolution(helper?.result, repairRequest);
    } catch (cause) {
      if (expectedActionId !== actionId) return { status: 'stale' };
      return markStaleReference(unusableReference(cause, { operation: resolveOperation, stage: 'helper' }));
    }
    activeRequest = repairRequest;
    artifactStamp = captureArtifact(repairRequest.groupId);
    const rows = reviewRows(response, repairRequest, displayFacts, recordLabels).map((row) => (
      staleRecordKeys.has(row.recordKey)
        ? { ...row, choice: null, repairRequired: true }
        : row
    ));
    installReviewDraft(response, repairRequest, rows, { repair: note });
    status.value = 'reviewing';
    showRepair(note);
    return { status: 'blocked', reason: 'stale-target' };
  };

  // Generate waits for the alignment work in flight (OV-3619); its check sets no status, so it reads `actionId` and
  // does not bump it: a review started meanwhile makes the check stale, never the check the review.
  const validateBeforeGenerate = async () => {
    if (working.value) return working.value;
    const expectedActionId = actionId;
    const plan = state.similarityAlignmentPlan.value;
    if (!plan) {
      repair.value = null;
      return { status: 'ok' };
    }
    // The plan is Linear draft state: only a Linear request draws it.
    if (state.mode.value !== 'linear') return { status: 'ok' };
    const group = getOrthogroupById(plan.groupId);
    const members = group ? getEnrichedOrthogroupMembers(group) : [];
    const check = classifyPlanAgainstCatalog({ plan, catalogFeatures: catalogNameIndex(state.featureCatalog.value).rows,
      groupAnchors: members.flatMap((member) => {
        try { return [anchorFromSource(member, 'Current Similarity Group member')]; } catch (_error) { return []; }
      }) });
    if (check.kind === 'stale-reference') return markStaleReference([{ text: check.reason }]);
    if (check.kind === 'current') {
      repair.value = null;
      return { status: 'ok' };
    }
    const { goneRecordKeys } = check;
    let request;
    try {
      request = buildHelperRequest({
        group,
        members,
        reference: plan.reference,
        request: currentRequest(),
        choices: planChoices(plan)
      });
    } catch (cause) {
      return markStaleReference(unusableReference(cause, { operation: 'align', stage: 'request-validation' }));
    }
    if (goneRecordKeys.size > 0) {
      return prepareStaleTargetRepair(plan, request, members, goneRecordKeys, expectedActionId);
    }
    try {
      // Python places the plan's anchors on the committed request (D5-13); the check plans and builds no layout, so it
      // reads no placement off the shown Result (one an older gbdraw drew has no record keys to read it by).
      const committed = baseline({ materializePlan: true, fromResult: false });
      const helper = await runHelperOperation(resolveOperation, { request,
        projection: decisionsOnlyProjection(committed.request), ...stagedResourcesOf(committed.canonical) });
      if (expectedActionId !== actionId) return { status: 'stale' };
      validateSimilarityAlignmentCheck(helper?.result, request);
    } catch (_cause) {
      if (expectedActionId !== actionId) return { status: 'stale' };
      const alignedKeys = new Set(
        plan.records.filter((/** @type {AlignmentPlanRecord} */ { status }) => status === 'aligned').map((/** @type {AlignmentPlanRecord} */ { recordKey }) => recordKey)
      );
      if (alignedKeys.size > 0) {
        return prepareStaleTargetRepair(plan, request, members, alignedKeys, expectedActionId);
      }
      return markStaleReference([{ text: msg('The exact reference is no longer usable with current facts.') }]);
    }
    repair.value = null;
    return { status: 'ok' };
  };

  const beforeRecordDrag = () => {
    pendingRecordDragBaseline = state.similarityAlignmentPlan.value
      ? baseline({ materializePlan: true })
      : null;
    return Boolean(pendingRecordDragBaseline);
  };

  const afterRecordDrag = ({ moved = true } = {}) => {
    if (!pendingRecordDragBaseline || !moved) {
      pendingRecordDragBaseline = null;
      return false;
    }
    const materializedPlan = state.similarityAlignmentPlan.value;
    installBaseState(pendingRecordDragBaseline);
    pendingRecordDragBaseline = null;
    materializedRecordDrag = clearCommittedPlan(msg('record moved manually.'));
    if (!materializedRecordDrag) return false;
    const recordKeys = currentRecordKeys();
    state.linearRecordTranslations.value = materializedTranslations(
      recordKeys,
      materializedPlan
    );
    materializedRecordDrag = false;
    return true;
  };

  const directionPreview = computed(() => {
    if (!draft.value) return null;
    // The draft's own response and binding, so the projection is never stale.
    const projected = /** @type {ProjectedDirections} */ (projectDraft());
    const { reference, rows, intent } = draft.value;
    return describeDirectionPreview({ projected, reference, rows, intent });
  });
  /** @param {DirectionIntent} intent */
  const setDirectionIntent = (intent) => {
    if (!draft.value || status.value !== 'reviewing') return {status:'rejected'};
    projectSimilarityAlignmentDirections({resolution:draft.value.response,
      expectedBinding:draft.value.binding, choices:rowChoices(), intent});
    draft.value = deepFreeze({...draft.value, intent:cloneJson(intent)});
    error.value = null;
    return {status:'selected'};
  };
  /** @param {string} mode */
  const setDirectionMode = (mode) => setDirectionIntent(mode === 'custom'
    ? {mode, byRecordKey:{}} : {mode});
  /**
   * @param {string} recordKey
   * @param {string} direction
   */
  const setCustomDirection = (recordKey, direction) => setDirectionIntent({mode:'custom',
    byRecordKey:{...draft.value?.intent?.byRecordKey, [recordKey]:direction}});
  // The Custom choice of a record, for its select: a record key is data, so only an own key
  // names a choice (OV-572); a record without one keeps its direction, as the projection reads it.
  /** @param {string} recordKey */
  const customDirection = (recordKey) => ownEntry(draft.value?.intent?.byRecordKey, recordKey) || 'keep';

  const unresolvedCount = computed(() => recordsNeedingChoice(draft.value?.rows || []).length);

  const refuseApply = () => applyRefusalOf({ blocked: actionBlock.value, away: Boolean(draft.value) && !workIsShown(),
    awayName: () => drawingNameOf(workDrawingId()), reviewing: status.value === 'reviewing' && Boolean(activeRequest),
    current: artifactIsCurrent, unresolved: unresolvedCount.value });
  // What the review shows; Apply itself asks again (`refuseApply`), as a source of the stamp may change unobserved.
  const applyRefusal = computed(refuseApply);
  const applyDisabledReason = computed(() => applyRefusal.value?.reason ?? '');

  return {
    draft,
    status,
    busy,
    error,
    summary,
    notice,
    repair,
    drawerReferenceKey,
    activePlanInspector,
    dialogOpen: computed(() => !automaticApply.value && Boolean(draft.value && status.value !== 'idle')),
    isDraftArtifactCurrent: artifactIsCurrent,
    reviewDrawingId: workDrawingId,
    // Whether the review is the shown drawing's: the one derivation the review's hold and its marks read (D-38).
    reviewIsShown: workIsShown,
    unresolvedCount,
    applyDisabledReason,
    canApply: computed(() => applyRefusal.value === null),
    validateBeforeGenerate,
    resetAlignment,
    clearForMutation: planClearOfDrawing(state, writeArtifactValues, endWorkOf, clearCommittedPlan),
    // An edit of a drawing's records that keeps its plan (a paste) ends that drawing's alignment work only.
    endWorkOf,
    notePlanReplaced,
    /**
     * The committed Session with the active plan materialized into the record
     * translations the Result draws, and no plan: the base a record placement starts from.
     * @returns {CommittedCanonicalSession}
     */
    materializedSession: () => /** @type {CommittedCanonicalSession} */ (baseline({ materializePlan: true }).canonical),
    repairBaseSession: repairBaseSessionReader(baseline),
    /** @param {unknown} recordKeys */
    retainForStableReorder: (recordKeys) => retainForStableReorder(state, recordKeys),
    beforeRecordDrag,
    afterRecordDrag,
    directionPreview,
    setDirectionMode,
    setCustomDirection,
    customDirection,
    resetPreview,
    resetDialogOpen,
    resetScope,
    openReset: () => {
      if (!state.similarityAlignmentPlan.value || busy.value) return;
      error.value = null; resetScope.value = 'positions'; resetDialogOpen.value = true;
    },
    cancelReset: () => { if (!busy.value) resetDialogOpen.value = false; },
    applyReset: () => resetAlignment(resetScope.value),
    /** @param {AlignmentStartOptions} options */
    startFromPopup: (options) => start({ ...options, source: 'popup' }),
    /** @param {{ groupId?: unknown, mode?: string } | undefined} options */
    startFromDrawer: (options) => start({
      ...options,
      reference: selectedDrawerReference(options?.groupId),
      source: 'drawer'
    }),
    drawerReferenceOptions,
    drawer,
    /**
     * @param {unknown} groupId
     * @param {string} key
     */
    setDrawerReference: (groupId, key) => {
      const option = drawerReferenceOptions(groupId).find((entry) => entry.key === key);
      drawerReferencePick.value = { key: option?.key || '', plan: state.similarityAlignmentPlan.value };
      return Boolean(option);
    },
    drawerDisabledReason,
    /**
     * @param {string} recordKey
     * @param {unknown} anchor `editRow` validates it
     */
    selectCandidate: (recordKey, anchor) => editRow(recordKey, { kind: 'select', anchor }),
    /** @param {string} recordKey */
    skipRecord: (recordKey) => editRow(recordKey, { kind: 'skip' }),
    applyDraft,
    cancel,
    arriveAtDrawing,
    endReviewOf,
    endReviewOutside,
    // A drawing switch, a list step's Undo or Redo and Generate wait for the alignment work in flight: it would end on
    // another drawing than it began on, or against another Result.
    workBusy: () => working.value,
    workReason: computed(() => tm(working.value?.reason ?? '')),
    /** @param {AliasSource} anchor */
    previewCandidate: (anchor) => {
      if (typeof previewCandidate === 'function') previewCandidate(anchor);
    },
    clearCandidatePreview: () => {
      if (typeof clearCandidatePreview === 'function') clearCandidatePreview();
    }
  };
};
