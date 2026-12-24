// @ts-check
// Where the house tooltip (`.ui-tooltip`, css/tailwind.input.css) sits: centred
// above its anchor at viewport coordinates, moved sideways only as far as it
// takes to keep the shown tooltip 15 px inside the viewport's sides (centred in
// the viewport when it is wider than the room that leaves), and below
// the anchor when the anchor is within 60 px of the top (header and browser
// frame) or the tooltip would not fit above (OV-2449: a long timing note). A help tip (HelpTip, components.js) and the whole hint of
// a cut field (app/field-hint.js) are placed here.

/**
 * The anchor's box in viewport coordinates (a DOMRect has these).
 * @typedef {{ top: number, bottom: number, left: number, width: number }} TooltipAnchor
 */
/**
 * The tooltip's position as CSS values of its `position: fixed` box.
 * @typedef {{ top: string, left: string, transform: string }} TooltipPlacement
 */
/**
 * The shown tooltip's box (an HTMLElement has these). Its width does not
 * depend on where it sits (`width: max-content` up to its max width).
 * @typedef {{ offsetWidth: number, offsetHeight: number }} TooltipBox
 */

/** The least room between the tooltip and a side of the viewport. */
const SIDE_GAP = 15;
/** The gap between the anchor and the tooltip. */
const GAP = 12;

/**
 * @param {TooltipAnchor} anchor
 * @param {TooltipBox | null} tooltip The shown tooltip, null before it is shown.
 * @param {number} viewportWidth
 * @returns {TooltipPlacement}
 */
export const placeTooltip = (anchor, tooltip, viewportWidth) => {
  const [width, height] = tooltip ? [tooltip.offsetWidth, tooltip.offsetHeight] : [0, 0];
  const halfWidth = width / 2 + SIDE_GAP;
  let left = anchor.left + anchor.width / 2;
  if (2 * halfWidth > viewportWidth) left = viewportWidth / 2;
  else if (left < halfWidth) left = halfWidth;
  else if (left > viewportWidth - halfWidth) left = viewportWidth - halfWidth;
  const below = anchor.top < 60 || anchor.top - GAP - height < 8;
  return {
    top: `${below ? anchor.bottom + GAP : anchor.top - GAP}px`,
    left: `${left}px`,
    transform: below ? 'translate(-50%, 0)' : 'translate(-50%, -100%)'
  };
};
