// @ts-check
export const FEATURE_ID_ATTRIBUTE = 'data-gbdraw-feature-id';
export const RENDERED_FEATURE_ID_ATTRIBUTE = 'data-gbdraw-rendered-feature-id';
export const FEATURE_PART_ATTRIBUTE = 'data-gbdraw-feature-part';
export const FEATURE_PART_BLOCK = 'block';
export const FEATURE_PART_CONNECTOR = 'connector';

export const FEATURE_SELECTOR = [
  `path[${FEATURE_ID_ATTRIBUTE}]`,
  `polygon[${FEATURE_ID_ATTRIBUTE}]`,
  `rect[${FEATURE_ID_ATTRIBUTE}]`,
  'path[id^="f"]',
  'polygon[id^="f"]',
  'rect[id^="f"]'
].join(', ');

/** @typedef {Map<string, Element[]>} FeatureElementIndex Rendered elements by normalized feature identity. */

/** An SVG root, or any element that holds the rendered features; the id lookup is optional. */
/** @typedef {Element & { getElementById?: (id: string) => Element | null }} FeatureSvgRoot */

/** @type {WeakMap<Element, FeatureElementIndex>} */
const featureElementIndexCache = new WeakMap();

const FEATURE_ELEMENT_SUFFIX_RE = /__(?:part|line)\d+$/;
const CONNECTOR_ID_SUFFIX_RE = /__line\d+$/;
// The id suffix of the stroke-only path Python draws over a block whose
// stroke must leave an end open (gbdraw/render/drawers/*/features.py).
const OUTLINE_ID_SUFFIX = '__outline';

/** @param {Element | null | undefined} element */
const elementDomId = (element) => String(element?.getAttribute?.('id') || element?.id || '').trim();

/** @param {unknown} value */
export const normalizeFeatureIdentity = (value) =>
  String(value || '').trim().replace(FEATURE_ELEMENT_SUFFIX_RE, '');

// The attributes a feature element's identity is read from, first the one
// that wins: the first that holds a value.
const IDENTITY_ATTRIBUTES = Object.freeze([RENDERED_FEATURE_ID_ATTRIBUTE, FEATURE_ID_ATTRIBUTE, 'id']);
/** @param {Element | null | undefined} element */
const identityAttributeOf = (element) => IDENTITY_ATTRIBUTES.find((name) => element?.getAttribute?.(name)) ?? null;

/** @param {Element | null | undefined} element */
export const getFeatureIdentity = (element) => {
  const name = identityAttributeOf(element);
  return normalizeFeatureIdentity(name === null ? element?.id : element?.getAttribute(name));
};

// A CSS selector of the elements of `element`'s tag whose identity is read
// from the same value of the same attribute as `element`'s (null: it has no
// identity), so a page stylesheet can draw a feature's elements without
// writing into them.
/** @param {Element} element */
export const featureElementSelector = (element) => {
  const name = identityAttributeOf(element);
  if (name === null) return null;
  const earlier = IDENTITY_ATTRIBUTES.slice(0, IDENTITY_ATTRIBUTES.indexOf(name))
    .map((other) => `:not([${other}]:not([${other}=""]))`).join('');
  return `${element.localName}[${name}="${CSS.escape(String(element.getAttribute(name)))}"]${earlier}`;
};

/** @param {Element | null | undefined} element */
export const getFeaturePart = (element) => {
  const explicitPart = String(element?.getAttribute?.(FEATURE_PART_ATTRIBUTE) || '').trim();
  if (explicitPart === FEATURE_PART_BLOCK || explicitPart === FEATURE_PART_CONNECTOR) {
    return explicitPart;
  }

  return CONNECTOR_ID_SUFFIX_RE.test(elementDomId(element)) ? FEATURE_PART_CONNECTOR : FEATURE_PART_BLOCK;
};

// An automatic feature underlay (gbdraw/annotations/feature_underlays.py): a
// feature-owned block the renderer draws without a stroke (`stroke="none"`,
// `stroke-width="0"`, gbdraw/render/drawers/*/annotations.py), not with the
// feature block stroke.
export const AUTO_FEATURE_UNDERLAY_ATTRIBUTE = 'data-gbdraw-auto-feature-underlay';
export const AUTO_FEATURE_UNDERLAY_STROKE = Object.freeze({ color: 'none', width: 0 });
/** @param {Element | null | undefined} element */
export const isAutoFeatureUnderlay = (element) => element?.getAttribute?.(AUTO_FEATURE_UNDERLAY_ATTRIBUTE) === 'true';

/** @param {Element | null | undefined} element */
const isFeatureFillTarget = (element) => (
  getFeaturePart(element) === FEATURE_PART_BLOCK
  && !elementDomId(element).endsWith(OUTLINE_ID_SUFFIX)
);

/** @param {Iterable<Element> | ArrayLike<Element> | null | undefined} elements */
export const filterFeatureFillTargets = (elements) =>
  Array.from(elements || []).filter(isFeatureFillTarget);

// The elements of one feature that show its block stroke as Python draws it:
// each element except a connector line (it keeps the line stroke, a separate
// control; Owner 2026-11-18) and except a block Python drew under an outline
// (the outline's id is the block's plus the outline suffix, found by id). That
// block (a partial feature's fill path) has no stroke; its outline, open at
// the partial end, carries the block stroke (OV-3725), so a stroke edit that
// reaches the fill path would close the open end (OV-3726). The stroke readers
// and both stroke writers (a feature's and a Legend row's) take the elements
// from here.
/** @param {Iterable<Element> | ArrayLike<Element> | null | undefined} elements */
export const featureStrokeElements = (elements) => {
  const all = Array.from(elements || []);
  const outlined = new Set(all.map(elementDomId).filter((id) => id.endsWith(OUTLINE_ID_SUFFIX)));
  return all.filter((element) => {
    if (getFeaturePart(element) === FEATURE_PART_CONNECTOR) return false;
    const id = elementDomId(element);
    return !id || !outlined.has(`${id}${OUTLINE_ID_SUFFIX}`);
  });
};

// The element among these that shows the block stroke Python drew: the first
// that carries the feature's stroke (`featureStrokeElements`) and is a block,
// by part (not a connector line), and not an automatic underlay. Connector
// lines come before their blocks in document order, so no reader takes the
// first element. Null without a block.
/** @param {Iterable<Element> | ArrayLike<Element> | null | undefined} elements */
export const drawnBlockStrokeElement = (elements) => featureStrokeElements(elements).find((element) => (
  getFeaturePart(element) === FEATURE_PART_BLOCK && !isAutoFeatureUnderlay(element)
)) || null;

/**
 * @param {FeatureSvgRoot | null | undefined} svg
 * @returns {FeatureElementIndex}
 */
export const buildFeatureElementIndex = (svg) => {
  /** @type {FeatureElementIndex} */
  const indexed = new Map();
  if (!svg) return indexed;
  Array.from(svg.querySelectorAll(FEATURE_SELECTOR)).forEach((element) => {
    const id = getFeatureIdentity(element);
    if (!id) return;
    if (!indexed.has(id)) indexed.set(id, []);
    // `indexed` holds `id` after the line above.
    /** @type {Element[]} */ (indexed.get(id)).push(element);
  });
  featureElementIndexCache.set(svg, indexed);
  return indexed;
};

/**
 * @param {FeatureSvgRoot | null | undefined} svg
 * @param {{ rebuild?: boolean }} [options]
 * @returns {FeatureElementIndex}
 */
export const getFeatureElementIndex = (svg, { rebuild = false } = {}) => {
  if (!svg) return new Map();
  const indexed = rebuild || !featureElementIndexCache.has(svg)
    ? buildFeatureElementIndex(svg)
    : (featureElementIndexCache.get(svg) || new Map());
  return indexed;
};

/** @param {FeatureSvgRoot | null | undefined} svg */
export const clearFeatureElementIndex = (svg) => {
  if (svg) featureElementIndexCache.delete(svg);
};

/**
 * @param {FeatureSvgRoot | null | undefined} svg
 * @param {unknown} featureId
 * @param {FeatureElementIndex | null} [featureIndex]
 * @returns {Element[]}
 */
export const getFeatureElements = (svg, featureId, featureIndex = null) => {
  const normalizedId = String(featureId || '').trim();
  if (!svg || !normalizedId) return [];

  const indexed = featureIndex || getFeatureElementIndex(svg);
  const indexedElements = indexed?.get?.(normalizedId);
  if (indexedElements?.length) return indexedElements;

  const byId = svg.getElementById?.(normalizedId) || svg.querySelector?.(`#${CSS.escape(normalizedId)}`);
  return byId ? [byId] : [];
};

/**
 * @param {FeatureSvgRoot | null | undefined} svg
 * @param {unknown} featureId
 * @param {FeatureElementIndex | null} [featureIndex]
 */
export const getFeatureFillElements = (svg, featureId, featureIndex = null) =>
  filterFeatureFillTargets(getFeatureElements(svg, featureId, featureIndex));
