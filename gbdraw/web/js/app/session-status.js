// @ts-check
// What the header and the error notice show: the Session title as typed and
// as the header names it (and whether it shows it whole), the error as the notice shows it, whether Save
// needs one Generate first, and the reload the notice offers. The
// composition root passes the state as a port.
import { normalizeUserFacingError } from '../utils/error-normalization.js';
import { t } from '../utils/i18n.js';
/** @import { WebState } from '../state.js' */

const { computed } = window.Vue;

/**
 * The Session title as the header shows it. Without a title it shows the
 * catalog text "Untitled session", which is never cut (`whole`: its button
 * takes the label's width); a title the user typed keeps the button's width and
 * may end with an ellipsis, shown whole on pointer and focus by app/field-hint.js.
 * @typedef {{ label: string, whole: boolean }} SessionTitleShown
 */

/**
 * Registers the `errorDisplay`, `sessionSaveNeedsGenerate` and
 * `sessionTitleShown` computeds; the root calls it where they stood.
 * @param {{ state: WebState }} ports
 */
export const createSessionStatus = ({ state }) => {
  const { errorLog, sessionTitle, results } = state;
  /** @param {unknown} value */
  const normalizeSessionTitle = (value) => {
    if (value === null || value === undefined) return '';
    return String(value).trim();
  };

  const errorDisplay = computed(() => normalizeUserFacingError(errorLog.value));
  // D-25: a Result without current feature metadata (a Session older than 40)
  // is saved only after one Generate; the notice comes from the same state.
  const sessionSaveNeedsGenerate = computed(() => results.value.length > 0 && !state.featureCatalog.value);
  const reloadAfterOperationError = () => window.location.reload();

  const sessionTitleShown = computed(/** @returns {SessionTitleShown} */ () => {
    const title = normalizeSessionTitle(sessionTitle.value);
    return title ? { label: title, whole: false } : { label: t('Untitled session'), whole: true };
  });
  return { normalizeSessionTitle, errorDisplay, sessionSaveNeedsGenerate, reloadAfterOperationError, sessionTitleShown };
};
