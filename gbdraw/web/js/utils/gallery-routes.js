// @ts-check
// The Interactive Gallery's addresses and tutorial state (#1383, PD-OI-108).
// The app's Gallery links read them here; `tools/hosted_pages/gallery.py` writes
// the pages themselves.

/**
 * The Gallery that the header and the footer open. The pip GUI ships no
 * Gallery, so every build opens gbdraw.app's.
 */
export const INTERACTIVE_GALLERY_URL = 'https://gbdraw.app/gallery/';

/** The hash that opens the tutorial on an example's page: the id of its section there. */
export const GALLERY_TUTORIAL_HASH = 'Tutorial';

/**
 * The path of an example's page: `<Gallery root path>/<id>`.
 * @param {string} galleryRootPath the Gallery's path without a final slash, e.g. `/gallery`
 * @param {string} exampleId
 * @returns {string}
 */
export const galleryExamplePath = (galleryRootPath, exampleId) => `${galleryRootPath}/${encodeURIComponent(exampleId)}`;

/** @typedef {'ready' | 'draft' | 'planned'} GalleryTutorialStatus */
/** @typedef {{ tutorial?: unknown, tutorialStatus?: unknown }} GalleryTutorialEntry */

/**
 * The state of an example's tutorial in the catalog (`examples.json`): its
 * `tutorialStatus`, or `ready` for an entry that names tutorial data without one.
 * @param {GalleryTutorialEntry | null | undefined} entry
 * @returns {GalleryTutorialStatus}
 */
const galleryTutorialStatus = (entry) => {
  const status = typeof entry?.tutorialStatus === 'string' ? entry.tutorialStatus.trim().toLowerCase() : '';
  if (status === 'ready' || status === 'draft' || status === 'planned') return status;
  return entry?.tutorial ? 'ready' : 'planned';
};

/**
 * Whether the public Gallery shows the example's tutorial: the entry names its
 * tutorial data and the tutorial is ready.
 * @param {GalleryTutorialEntry | null | undefined} entry
 * @returns {boolean}
 */
export const galleryTutorialPublished = (entry) => Boolean(entry?.tutorial) && galleryTutorialStatus(entry) === 'ready';
