// @ts-check
// A shown list that leaves items out, and what stands for them: a list cut to a line limit with the one line that
// stands for the rest (OV-3495; the Load repair dialog and the preview's notices, `NoticeLines` in components.js), and
// a list in a sentence that ends in how many more (`listWithMoreText`).
import { englishCountText, englishListText, listText, tn } from './i18n.js';

/**
 * @template T
 * @typedef {{ readonly shown: readonly T[], readonly rest: readonly T[] }} LimitedList
 *   A list cut to its line limit: the items it shows, and the rest that one `moreLine` stands for.
 */

/**
 * A list within `limit` lines: all of it when it fits, else its first `limit - 1` items and the rest, which one
 * `moreLine(rest.length)` stands for. `limit` is a whole number of at least 1 (1 shows only the `moreLine`).
 * @template T
 * @param {readonly T[]} items
 * @param {number} limit
 * @returns {LimitedList<T>}
 */
export const limitedList = (items, limit) => Object.freeze(items.length > limit
  ? { shown: Object.freeze(items.slice(0, limit - 1)), rest: Object.freeze(items.slice(limit - 1)) }
  : { shown: Object.freeze([...items]), rest: Object.freeze([]) });

/**
 * The line that stands for the rest of a `limitedList`, in the shown UI language.
 * @param {number} count `rest.length`
 * @returns {string}
 */
export const moreLine = (count) => tn(count, 'and one more', 'and {count} more');

/**
 * The first items of a list and how many it leaves out, as one list that ends in "and" (`listText`): "A, B, C, and
 * one more", "A, B, C, and 2 more"; the items alone ("A, B, and C") when it leaves none out (`more` absent, 0 or
 * below). The item that stands for the rest, "one more" / "{count} more", names no kind of item, so one pair serves
 * every such list (file names, color keys, the values of a Load repair, the files of an upload), and a language words
 * it with a noun that suits any kind (the Japanese counter 件). The one owner of that list; `english` words it in English in every
 * UI language (the English text of an error, utils/error-normalization.js) with the English forms of the same pair
 * (`englishCountText`, `englishListText`).
 * @param {readonly string[]} items each already a shown text
 * @param {number} [more] how many items the list leaves out after `items`
 * @param {boolean} [english]
 * @returns {string}
 */
export const listWithMoreText = (items, more = 0, english = false) => {
  const rest = more > 0 ? [english ? englishCountText(more, 'one more', '{count} more') : tn(more, 'one more', '{count} more')] : [];
  return english ? englishListText([...items, ...rest]) : listText([...items, ...rest]);
};
