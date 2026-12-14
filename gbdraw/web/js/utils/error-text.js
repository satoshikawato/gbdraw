// @ts-check
// The one display of user-facing error text (D-17). The wording owner,
// `normalizeUserFacingError` (R6), returns the English `summary` and the parts
// it is composed of (`summaryParts`; `noteParts` of a live-edit failure). A
// display shows the parts through `errorText`, which renders them with the UI
// translation, joined with the UI language's sentence separator (a space in
// English, none in Japanese and Chinese); in English it returns the composed
// English text. Templates
// reach it through `app.config.globalProperties` (app.js).
import { listWithMoreText, renderErrorText } from './error-normalization.js';
import { itemListText, listText, sentenceSeparator, tm, tmx } from './i18n.js';

/** @import { ErrorTextList, ErrorTextPart, PartText } from './error-normalization.js' */

/** @type {PartText} */
const shownText = (text, params, context) => (context === undefined ? tm(text, params) : tmx(context, text, params));

/**
 * A list value as the UI language lists shown items.
 * @param {ErrorTextList} list
 * @returns {string}
 */
const shownList = ({ items, and, more }) => (more ? listWithMoreText(items, more) : and ? listText(items) : itemListText(items));

/**
 * The shown text of error text parts.
 * @param {readonly ErrorTextPart[]} parts
 * @returns {string}
 */
export const errorText = (parts) => renderErrorText(parts, shownText, sentenceSeparator(), shownList);

/**
 * The shown text of one value of a part: a part through its key, a list as the UI language lists items.
 * @param {ErrorTextPart | ErrorTextList} value
 * @returns {string}
 */
export const errorValueText = (value) => ('items' in value ? shownList(value) : errorText([value]));
