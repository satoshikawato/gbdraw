// @ts-check
// The Circular record panel: the record names and the record select's options
// and error, whether a single record's own fields apply, and the Record Order
// rows of a multi-record canvas. The composition root passes the state, the
// mode, the session admission, the shown-drawing readers, and the record
// refresh as ports.
import { circularDiscoveryForInput } from '../services/record-discovery.js';
import { circularDrawingRecordSet, circularRecordEntries, circularRecordSelection, formatRecordLength } from '../services/record-options.js';
import { cardHoldsRecordKey, circularRecordsOff, circularRecordsToDraw, recordKeyExpansion } from '../services/record-draw-selection.js';
import { circularSourceInputs } from '../services/input-types.js';
import { catalogUnitRecords } from '../services/linear-units.js';
import { msg, t, tm, tn } from '../utils/i18n.js';
import { circularRecordLayoutOf } from '../services/one-circle-layout.js';
import { RECORDS_NOT_INSPECTED_LABEL } from './linear-record-selector.js';
import { buildDefaultMultiRecordPositions, multiRecordPlacesInRowOrder } from './run-analysis.js';
/** @import { DiagramMode, DrawingState, SessionBusy, WebState } from '../state.js' */
/** @import { MultiRecordPosition } from '../services/config.js' */
/** @import { MultiRecordPlace } from './run-analysis.js' */
/** @import { ShownRecordName } from './shown-drawing-readers.js' */
/** @import { RecordNoticeName } from '../services/annotation-warnings.js' */

const { computed } = window.Vue;

/**
 * A mode panel's mutating handler: the session's busy answer, nothing when the
 * shown drawing is of another mode, else `action` on the shown drawing.
 * @typedef {<T>(drawingMode: DiagramMode, action: (drawing: DrawingState) => T) => T | SessionBusy | undefined} ShownAction
 */
/** @typedef {(drawingMode: DiagramMode) => DrawingState | null} ShownDrawingOfMode The shown drawing when it is of that mode. */

/**
 * @typedef {object} CircularRecordPresentationPorts
 * @property {WebState} state
 * @property {{ readonly value: DiagramMode }} mode The shown drawing's mode.
 * @property {{ readonly value: boolean }} semanticMutationAvailable No session operation holds the inputs.
 * @property {() => SessionBusy | null} sessionOperationAvailability
 * @property {ShownDrawingOfMode} shownDrawingOfMode
 * @property {() => unknown} refreshCircularRecordOrder The record read of the shown drawing, with its Record Order.
 * @property {(drawing: { id: string }) => ReadonlyMap<string, ShownRecordName>} shownRecordIds The record ID the
 *   Result a drawing shows names each of its records by, by record key; empty while it shows no Result of its own
 *   (app/shown-drawing-readers.js).
 */

// The file name a record's label begins with: its card's file when the drawing has several source cards.
/** @param {DrawingState} drawing @returns {(uid: string) => string} */
const cardFileNames = (drawing) => {
  const cards = circularSourceInputs(drawing.inputType.value, drawing.circularSources);
  const names = new Map(cards.length > 1 ? cards.map((card) => [card.uid, String(card.primaryFile?.name || '')]) : []);
  return (uid) => names.get(uid) || '';
};

// A record's name, read or not (D-98, D-100): its card's file name when the drawing
// has several cards (`cardFileNames`), its record ID, and its `#k` when that ID
// repeats in its file or is unsafe (`usesIndex`); the Record select writes the
// record's length between the ID and the `#k`.
/** @param {string} fileName @param {string} recordId */
const recordName = (fileName, recordId) => `${fileName ? `${fileName}: ` : ''}${recordId}`;
/** @param {{ usesIndex: boolean, selector: string }} entry */
const recordIndexSuffix = (entry) => (entry.usesIndex ? ` [${entry.selector}]` : '');

/**
 * The name of a value no entry names (`recordEntryOf`): a record identity by its
 * card's file name, with `#k` for the k-th record of a file; any other value (a
 * kept `#N`, a record ID) as it is.
 * @param {DrawingState} drawing
 * @param {string} value
 */
const unnamedRecordName = (drawing, value) => {
  const card = drawing.circularSources.find((source) => cardHoldsRecordKey(source.uid, value));
  if (!card) return value;
  const [input] = circularSourceInputs(drawing.inputType.value, [card]);
  const fileName = String(input.primaryFile?.name || '') || card.uid;
  const k = recordKeyExpansion(value, card.uid);
  return k === null ? fileName : `${fileName} #${k}`;
};

/**
 * The parts of a record's named entry (`recordEntryOf`) its Record Order row names it by.
 * @typedef {{ uid: unknown, recordId: string, selector: string, usesIndex: boolean }} RecordOrderEntry
 */
// A Record Order row names its record by identity, read or not, from its entry: with
// several cards as the Record select does (`n` null), with one card by its number `n`
// (its `#k`) and its record ID.
/** @param {DrawingState} drawing @param {RecordOrderEntry} entry @returns {RecordNoticeName} */
const recordOrderName = (drawing, entry) => {
  const fileName = cardFileNames(drawing)(String(entry.uid));
  return fileName ? { n: null, record: `${recordName(fileName, entry.recordId)}${recordIndexSuffix(entry)}` }
    : { n: entry.selector.replace(/^#/, ''), record: entry.recordId };
};
/** @param {DrawingState} drawing @param {RecordOrderEntry} entry */
const recordOrderLabel = (drawing, entry) => {
  const { n, record } = recordOrderName(drawing, entry);
  return n === null ? record : `#${n} (${record})`;
};

/**
 * The record key Python's request index names in the shown Results (OV-4371): Python counts a record's index over the
 * records its request draws, in request order, whatever the grouping, and the Results' catalog items list those
 * records in turn (one Result: every record; separate diagrams: one each, in Result order). Null for an index that is
 * no record of the warning's Result.
 * @param {readonly { recordKeys: string[], windowOf?: Record<string, string> }[]} items The admitted catalog's items,
 *   one per Result in Result order.
 * @param {{ resultIndex: number, recordIndex: number }} unit
 * @returns {string | null}
 */
const requestRecordKeyOf = (items, { resultIndex, recordIndex }) => {
  const before = items.slice(0, resultIndex).reduce((count, item) => count + item.recordKeys.length, 0);
  const item = items[resultIndex];
  const at = recordIndex - before;
  return item && at >= 0 ? (catalogUnitRecords(item.recordKeys, item.windowOf).recordKeys[at] ?? null) : null;
};

/**
 * The names of the shown Circular drawing's records, read or not: the one owner of how the Record select, the Record
 * Order rows and a notice of the shown Result name a record by its identity.
 * @param {Pick<CircularRecordPresentationPorts, 'state' | 'shownDrawingOfMode' | 'shownRecordIds'>} ports
 */
const createCircularRecordNames = ({ state, shownDrawingOfMode, shownRecordIds }) => {
  /**
   * The named entry of a record identity (`<uid>`, `<uid>:<k>`), read or not; the
   * one owner of the parts a Record select or Record Order label names a record
   * by. A read record's entry is its `circularRecordEntries` entry. An unread one
   * (OV-2949, OV-2959) is named from the records the shown Result names
   * (`shownRecordIds`) the same way; as the Result names only the records it drew,
   * the k-th record of a file keeps its `#k` unless its ID suffices
   * (`ShownRecordName`): the committed request selected it by its record ID, which
   * the Web writes only for an ID that is unique and safe in its file, or drew its
   * whole file, so a repeat shows among the named records (reviews 1 and 2 of
   * #1778). Null for a record the Result does not
   * name and for a value that is no identity.
   * @param {DrawingState} drawing
   * @param {string} value
   */
  const recordEntryOf = (drawing, value) => {
    const read = circularRecordEntries(drawing.circularRecordList.value).find((record) => record.value === value);
    if (read) return read;
    const card = drawing.circularSources.find((source) => cardHoldsRecordKey(source.uid, value));
    if (!card) return null;
    const named = [...shownRecordIds(drawing)].filter(([key]) => cardHoldsRecordKey(card.uid, key))
      .map(([identity, { recordId, idSuffices }]) => {
        const k = recordKeyExpansion(identity, card.uid);
        return { uid: card.uid, identity, k: k ?? 1, selector: `#${k ?? 1}`, record_id: recordId, provenUnique: k === null || idSuffices };
      });
    const entry = circularRecordEntries(named).find((record) => record.value === value);
    return entry ? { ...entry, usesIndex: entry.usesIndex || !entry.provenUnique } : null;
  };
  // The Record select's name of a value whose record it does not list (its synthetic option and its error).
  /** @param {DrawingState} drawing @param {string} value */
  const selectedRecordName = (drawing, value) => {
    const entry = recordEntryOf(drawing, value);
    return entry ? `${recordName(cardFileNames(drawing)(String(entry.uid)), entry.recordId)}${recordIndexSuffix(entry)}`
      : unnamedRecordName(drawing, value);
  };
  /** @param {unknown} identity */
  const getCircularRecordOrderLabel = (identity) => {
    const normalized = String(identity || '').trim();
    if (!normalized) return '';
    const drawing = state.activeDrawing();
    const entry = recordEntryOf(drawing, normalized);
    return entry ? recordOrderLabel(drawing, entry) : unnamedRecordName(drawing, normalized);
  };
  /**
   * The Record Order name (`recordOrderName`) of a record a notice of the shown Circular Results names by its
   * Result and request index (Python's, as an annotation warning gives them; OV-4371): the record key that index
   * names among the records the request draws (`requestRecordKeyOf`), named by its entry. Null outside Circular,
   * without a catalog, for an index that is no record of the Result, and for a record whose entry cannot be read
   * (its card removed): the notice then names the record by its ID only, never by its place among the drawn records.
   * @param {{ resultIndex: number, recordIndex: number }} unit
   * @returns {RecordNoticeName | null}
   */
  const shownResultRecordLabel = (unit) => {
    const drawing = shownDrawingOfMode('circular');
    const items = state.featureCatalog.value?.items;
    const recordKey = drawing === null || !items ? null : requestRecordKeyOf(items, unit);
    const entry = drawing === null || recordKey === null ? null : recordEntryOf(drawing, recordKey);
    return drawing === null || entry === null ? null : recordOrderName(drawing, entry);
  };
  return { selectedRecordName, getCircularRecordOrderLabel, shownResultRecordLabel };
};

/**
 * The record select, its inspection, and the single-record fields of the shown Circular drawing.
 * @param {CircularRecordPresentationPorts} ports
 */
export const createCircularRecordPresentation = ({
  state, mode, semanticMutationAvailable, sessionOperationAvailability, shownDrawingOfMode, refreshCircularRecordOrder,
  shownRecordIds
}) => {
  const { selectedRecordName, getCircularRecordOrderLabel, shownResultRecordLabel } = createCircularRecordNames({
    state, shownDrawingOfMode, shownRecordIds
  });

  const circularRecordDiscoveryState = computed(() => circularDiscoveryForInput(state.activeDrawing()));
  const circularRecordInspectionEnabled = computed(() => semanticMutationAvailable.value
    && mode.value === 'circular'
    && circularRecordDiscoveryState.value.hasInput
    && circularRecordDiscoveryState.value.status !== 'loading'
    && !state.semanticFileWatchersSuppressed.value);
  const inspectCircularSourceRecords = () => sessionOperationAvailability() || (circularRecordInspectionEnabled.value
    ? refreshCircularRecordOrder()
    : Promise.resolve({ status: 'unavailable', reason: msg('Source inspection is unavailable.') }));
  const circularRecordPresentationEntries = () => circularRecordEntries(circularRecordDiscoveryState.value.records);

  // OV-3340: the records the next Generate draws (`circularDrawingRecordSet`, the request's own owner): the record
  // the Record select names alone, else the ON records.
  const circularDrawnRecordCount = computed(() => {
    const drawing = shownDrawingOfMode('circular');
    return drawing ? circularDrawingRecordSet(circularRecordDiscoveryState.value.records, drawing).records.length : 0;
  });
  const circularRecordPresentationOptions = computed(() => {
    const drawing = state.activeDrawing();
    const entries = circularRecordPresentationEntries();
    const fileNameOf = cardFileNames(drawing);
    const current = String(drawing.form.circular_record_selector || '').trim();
    const selection = circularRecordSelection(entries, current);
    const shown = selectedRecordName(drawing, current);
    // Without an inspected catalog the saved selector is unverified, not missing.
    const inspected = circularRecordDiscoveryState.value.status === 'ready';
    // The automatic option describes the all-records choice: the ON records it draws.
    const drawnCount = circularRecordsToDraw(entries, circularRecordsOff(drawing, entries)).length;
    const layout = circularRecordLayoutOf(drawing);
    // OV-379: a source whose records are not read says so, as the Linear select does.
    const automaticLabel = circularRecordDiscoveryState.value.status === 'deferred'
      ? tm(RECORDS_NOT_INSPECTED_LABEL)
      // OV-2839, D-11: the canvas and one circle draw every ON record in one figure; the label names the layout.
      : layout === 'one_circle' && entries.length > 1
        ? (drawnCount < entries.length ? tn(entries.length, '{drawn} of {count} record (One circle)', '{drawn} of {count} records (One circle)', { drawn: drawnCount }) : t('All records (One circle)'))
      : layout === 'grid' && entries.length > 1
        ? (drawnCount < entries.length ? tn(entries.length, '{drawn} of {count} record (Multi-Record Canvas)', '{drawn} of {count} records (Multi-Record Canvas)', { drawn: drawnCount }) : t('All records (Multi-Record Canvas)'))
        : entries.length > 1 || drawing.adv.circular_grouping_intent === 'batch'
          ? (drawnCount < entries.length ? tn(entries.length, '{drawn} of {count} record (separate diagrams)', '{drawn} of {count} records (separate diagrams)', { drawn: drawnCount }) : t('All records (separate diagrams)'))
          : t('Automatic (single record)');
    return [
      { value: '', label: automaticLabel, synthetic: false },
      ...(current && selection.status !== 'resolved'
        ? [{
            value: current,
            label: !inspected ? t('{selector} (not inspected)', { selector: shown })
              : selection.status === 'ambiguous' ? t('{selector} (ambiguous)', { selector: shown })
                : t('{selector} (not found)', { selector: shown }),
            synthetic: true
          }]
        : []),
      ...entries.map((record) => ({
        value: record.value,
        label: `${recordName(fileNameOf(String(record.uid)), record.recordId)} (${formatRecordLength(record.recordLength)})${recordIndexSuffix(record)}`,
        synthetic: false
      }))
    ];
  });

  const circularRecordPresentationError = computed(() => {
    const drawing = state.activeDrawing();
    const current = String(drawing.form.circular_record_selector || '').trim();
    if (!current || circularRecordDiscoveryState.value.status !== 'ready') return '';
    const selection = circularRecordSelection(circularRecordPresentationEntries(), current);
    if (selection.status === 'ambiguous') {
      return t('Record selector \'{selector}\' is ambiguous in the current input.', { selector: selectedRecordName(drawing, current) });
    }
    if (selection.status === 'missing') {
      return t('No record in the current input matches the record selector \'{selector}\'.', { selector: selectedRecordName(drawing, current) });
    }
    return '';
  });

  // Why a Circular record's own fields (crop, orientation, title lines) are
  // unavailable, in the order the sidebar explains it; '' when they are not.
  const circularOwnRecordBlock = computed(() => {
    const drawing = state.activeDrawing();
    const layout = circularRecordLayoutOf(drawing);
    if (layout !== 'separate') return layout === 'one_circle' ? 'one-circle' : 'multi-record-canvas';
    if (circularRecordDiscoveryState.value.status !== 'ready') return 'not-inspected';
    const entries = circularRecordPresentationEntries();
    const selection = circularRecordSelection(entries, drawing.form.circular_record_selector);
    return drawing.adv.circular_grouping_intent !== 'batch'
      && (selection.status === 'resolved' || (selection.status === 'unspecified' && entries.length === 1))
      ? '' : 'no-single-record';
  });
  const circularSingleRecordPresentationEnabled = computed(() => mode.value === 'circular' && !circularOwnRecordBlock.value);
  // The shown drawing's record layout (`circularRecordLayoutOf`), which the layout checkboxes and texts name.
  const circularRecordLayout = computed(() => circularRecordLayoutOf(state.activeDrawing()));
  return {
    getCircularRecordOrderLabel, shownResultRecordLabel, circularRecordDiscoveryState, circularRecordInspectionEnabled,
    inspectCircularSourceRecords, circularDrawnRecordCount, circularRecordPresentationOptions, circularRecordPresentationError,
    circularOwnRecordBlock, circularSingleRecordPresentationEnabled, circularRecordLayout
  };
};

/** @param {DrawingState} drawing */
export const buildDefaultCircularRecordPositions = (drawing) => buildDefaultMultiRecordPositions(
  drawing.circularRecordList.value.map((entry) => entry.identity)
);

/**
 * @param {DrawingState} drawing
 * @param {MultiRecordPosition | null | undefined} position
 */
const circularRecordRowOf = (drawing, position) => {
  const rowValue = Number(position?.row);
  const maxRow = Math.max(1, Array.isArray(drawing.adv.multi_record_positions) ? drawing.adv.multi_record_positions.length : 1);
  if (!Number.isInteger(rowValue) || rowValue <= 0) return 1;
  return Math.min(rowValue, maxRow);
};

/** @param {DrawingState} drawing */
const sortCircularRecordPositionsByRow = (drawing) => {
  if (!Array.isArray(drawing.adv.multi_record_positions) || drawing.adv.multi_record_positions.length <= 1) return;
  const sorted = multiRecordPlacesInRowOrder(drawing.adv.multi_record_positions).map(({ position }) => ({ ...position }));
  drawing.adv.multi_record_positions.splice(0, drawing.adv.multi_record_positions.length, ...sorted);
};

/**
 * The places the Record Order list shows, in its order. One circle draws its records in one order, by row, then list
 * order (`multiRecordPlacesInRowOrder`), and lists them so, with no row; the Canvas lists the stored order, each record
 * with its row.
 * @param {DrawingState} drawing @returns {MultiRecordPlace[]}
 */
const circularRecordOrderPlacesOf = (drawing) => {
  /** @type {MultiRecordPosition[]} */
  const positions = drawing.adv.multi_record_positions;
  return circularRecordLayoutOf(drawing) === 'one_circle'
    ? multiRecordPlacesInRowOrder(positions) : positions.map((position, index) => ({ position, index }));
};

/**
 * The index in `adv.multi_record_positions` of the place whose record an Up (`step` -1) or Down (+1) of the record at
 * `index` trades places with, or -1. On One circle it is the next place in drawn order, in any row; on the Canvas the
 * next entry of the list when it is in the same row (each row's left-to-right order).
 * @param {DrawingState} drawing @param {number} index @param {-1 | 1} step
 */
const circularRecordOrderNeighbor = (drawing, index, step) => {
  /** @type {MultiRecordPosition[]} */
  const positions = drawing.adv.multi_record_positions;
  if (!Number.isInteger(index) || index < 0 || index >= positions.length) return -1;
  if (circularRecordLayoutOf(drawing) === 'one_circle') {
    const order = multiRecordPlacesInRowOrder(positions).map((place) => place.index);
    return order[order.indexOf(index) + step] ?? -1;
  }
  const other = index + step;
  return other >= 0 && other < positions.length
    && circularRecordRowOf(drawing, positions[index]) === circularRecordRowOf(drawing, positions[other]) ? other : -1;
};

/**
 * Trades the records of two places of the Record Order list; each place keeps its row, so the Canvas keeps its count
 * of records per row, and a trade in one row is the trade of the two entries.
 * @param {DrawingState} drawing @param {number} index @param {-1 | 1} step
 */
const moveCircularRecordOrderIn = (drawing, index, step) => {
  const idx = Number(index);
  const other = circularRecordOrderNeighbor(drawing, idx, step);
  if (other < 0) return;
  /** @type {MultiRecordPosition[]} */
  const positions = drawing.adv.multi_record_positions;
  const next = [...positions];
  next[idx] = { ...positions[other], row: positions[idx].row };
  next[other] = { ...positions[idx], row: positions[other].row };
  positions.splice(0, positions.length, ...next);
};

/**
 * @typedef {object} CircularRecordOrderPorts
 * @property {ShownAction} shownAction
 * @property {ShownDrawingOfMode} shownDrawingOfMode
 */

/**
 * The Record Order rows of the shown Circular drawing: each record's row, and its moves (within the row on the Canvas,
 * across rows on One circle).
 * @param {CircularRecordOrderPorts} ports
 */
export const createCircularRecordOrder = ({ shownAction, shownDrawingOfMode }) => {
  /** @param {MultiRecordPosition | null | undefined} position */
  const getCircularRecordRow = (position) => {
    const drawing = shownDrawingOfMode('circular');
    return drawing ? circularRecordRowOf(drawing, position) : 1;
  };

  const getCircularRecordRowOptions = () => {
    const drawing = shownDrawingOfMode('circular');
    if (!drawing) return [1];
    const count = Array.isArray(drawing.adv.multi_record_positions) ? drawing.adv.multi_record_positions.length : 0;
    const maxRow = Math.max(1, count);
    return Array.from({ length: maxRow }, (_unused, index) => index + 1);
  };

  /** @param {number} index @param {unknown} rowValue */
  const setCircularRecordRow = (index, rowValue) => shownAction('circular', (drawing) => {
    const idx = Number(index);
    if (!Number.isInteger(idx) || idx < 0 || idx >= drawing.adv.multi_record_positions.length) return;
    const target = drawing.adv.multi_record_positions[idx];
    if (!target || typeof target !== 'object' || Array.isArray(target)) return;
    const maxRow = Math.max(1, drawing.adv.multi_record_positions.length);
    const parsedRow = Number(rowValue);
    const normalizedRow = Number.isInteger(parsedRow) && parsedRow > 0 ? Math.min(parsedRow, maxRow) : 1;
    target.row = normalizedRow;
    sortCircularRecordPositionsByRow(drawing);
  });

  /** The places the Record Order list shows (`circularRecordOrderPlacesOf`). @returns {MultiRecordPlace[]} */
  const circularRecordOrderPlaces = () => {
    const drawing = shownDrawingOfMode('circular');
    return drawing ? circularRecordOrderPlacesOf(drawing) : [];
  };

  /** @param {number} index */
  const canMoveCircularRecordOrderUp = (index) => {
    const drawing = shownDrawingOfMode('circular');
    return drawing ? circularRecordOrderNeighbor(drawing, Number(index), -1) >= 0 : false;
  };

  /** @param {number} index */
  const canMoveCircularRecordOrderDown = (index) => {
    const drawing = shownDrawingOfMode('circular');
    return drawing ? circularRecordOrderNeighbor(drawing, Number(index), 1) >= 0 : false;
  };

  /** @param {number} index */
  const moveCircularRecordOrderUp = (index) => shownAction('circular', (drawing) => moveCircularRecordOrderIn(drawing, index, -1));

  /** @param {number} index */
  const moveCircularRecordOrderDown = (index) => shownAction('circular', (drawing) => moveCircularRecordOrderIn(drawing, index, 1));

  const resetCircularRecordOrder = () => shownAction('circular', (drawing) => {
    const defaults = buildDefaultCircularRecordPositions(drawing);
    drawing.adv.multi_record_positions.splice(0, drawing.adv.multi_record_positions.length, ...defaults);
  });
  return {
    getCircularRecordRow, getCircularRecordRowOptions, setCircularRecordRow, circularRecordOrderPlaces,
    canMoveCircularRecordOrderUp, canMoveCircularRecordOrderDown, moveCircularRecordOrderUp, moveCircularRecordOrderDown,
    resetCircularRecordOrder
  };
};
