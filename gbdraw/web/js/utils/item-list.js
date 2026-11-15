// @ts-check
// Shown items one after the other with no conjunction (record ids, gene names, file names, ranges, translated
// names), separated as the shown UI language separates them: the one owner of that separator. A list that ends in
// "and" is `listText` in i18n.js.

/**
 * Shown items as one list: `A, B, C` in English and every shipped UI language (the same bytes as
 * `items.join(', ')`). No items show as the empty text.
 * @param {readonly string[]} items each already a shown text
 * @returns {string}
 */
export const itemListText = (items) => items.join(', ');
