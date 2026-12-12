// The markup of a drawn figure with each element's attributes in name order, run in the page
// (`(await import('/tests/web/helpers/figure-markup.mjs')).figureMarkup(svg)`), for comparing two figures
// drawn separately: live and Generate, the page that saved a Session and the page that loaded it, a figure
// before an edit and after its Undo. Attribute order is not part of the figure, and in Chromium it follows
// timing: a style set through `element.style` (the cursor the preview binder gives a draggable item) enters
// the element's attribute list only when something first reads the element, so it lands before or after an
// attribute the binder adds in a later step. A copy is reordered; the shown figure is not touched.
export const figureMarkup = (root) => {
  const copy = root.cloneNode(true);
  for (const element of [copy, ...copy.querySelectorAll('*')]) {
    const attributes = [...element.attributes].sort((left, right) => (left.name < right.name ? -1 : left.name > right.name ? 1 : 0));
    for (const attribute of attributes) element.removeAttributeNode(attribute);
    for (const attribute of attributes) element.setAttributeNode(attribute);
  }
  return copy.outerHTML;
};
