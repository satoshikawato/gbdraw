// @ts-check
// The name Load gives the file of each Session resource (Python's `loaded_resource_names` in
// gbdraw/session_migration.py): a pure naming rule over a request's resources and its Web file bindings. It imports
// nothing, so every reader (Save, the render and helper staging, the session request writer) takes it from here.

/**
 * @param {unknown} value
 * @returns {value is Record<string, unknown>}
 */
const isPlainRecord = (value) => Boolean(value) && typeof value === 'object' && !Array.isArray(value);

/**
 * A name as a Session stores it: a string as is, anything else none. Load reads every name so (Python's
 * `loaded_resource_file_name` in gbdraw/session_migration.py reads them raw too), and the writer keeps a picked
 * file's name as given (`storedResourceName`), so a name holds what the file was called, spaces and control
 * characters included. No read name becomes a path: a run stages each file under its index, and the name travels apart.
 * @param {unknown} name
 * @returns {string}
 */
export const nameAsStored = (name) => (typeof name === 'string' ? name : '');

/**
 * `name` without each leading "<resource ID>-" while a name remains: the Web writer names a resource "<ID>-<file>"
 * (`storedResourceName`), so Load shows a resource that stores no name of its own by what follows. Python's
 * `_without_resource_id_prefix` (gbdraw/session_migration.py) does the same for the CLI and for the Sessions it moves
 * to the current writer; the vector of tools/twins.json row `vector:tests/fixtures/resource-id-prefix-vectors.json`
 * pins both.
 * @param {string} resourceId
 * @param {string} name
 * @returns {string}
 */
export const withoutResourceIdPrefix = (resourceId, name) => {
  const prefix = `${resourceId}-`;
  let shown = name;
  while (shown.startsWith(prefix) && shown.length > prefix.length) shown = shown.slice(prefix.length);
  return shown;
};

/**
 * The name the Web writer stores a resource under: "<resource ID>-<file name as given>", each '/' and '\\' made '_'
 * (Python's Session check keeps the text after the last separator, `safe_embedded_filename`, which would drop the ID
 * and let two names collide), a leading "<ID>-" not doubled, and "resource.dat" for a file without a name. The one
 * owner of a stored name: session-request.js adds files by it, and session-resources.js allocates Save's names by it.
 * @param {string} resourceId
 * @param {unknown} name
 * @returns {string}
 */
export const storedResourceName = (resourceId, name) => (
  `${resourceId}-${withoutResourceIdPrefix(resourceId, nameAsStored(name).replace(/[\\/]/g, '_')) || 'resource.dat'}`
);

/**
 * The original name `webFiles.resourceOriginalNames` gives a resource, as stored; '' when it gives none.
 * @param {Readonly<Record<string, unknown>>} originalNames `webFiles.resourceOriginalNames`.
 * @param {string} resourceId
 * @returns {string}
 */
const originalResourceFileName = (originalNames, resourceId) => (
  nameAsStored(Object.hasOwn(originalNames, resourceId) ? originalNames[resourceId] : '')
);

/**
 * The name a resource's descriptor stores, without the "<resource ID>-" prefix the Web writer adds.
 * @param {string} resourceId
 * @param {unknown} storedName The descriptor's `name`.
 * @returns {string}
 */
const storedResourceFileName = (resourceId, storedName) => (
  withoutResourceIdPrefix(resourceId, nameAsStored(storedName))
);

/**
 * The name Load gives the file of a Session resource that no binding names: its original name, else its stored name
 * without the "<resource ID>-" prefix. The Save allocator compares a committed resource by it (OV-4123).
 * @param {Readonly<Record<string, unknown>>} originalNames `webFiles.resourceOriginalNames`.
 * @param {string} resourceId
 * @param {unknown} storedName The descriptor's `name`.
 * @returns {string}
 */
export const loadedResourceFileName = (originalNames, resourceId, storedName) => (
  originalResourceFileName(originalNames, resourceId) || storedResourceFileName(resourceId, storedName)
);

/**
 * The name a drawing's Web file bindings (schema 1 or 2, composites included) give each resource they name: Load names
 * the file of a binding by it (`webBindingAsLegacyFile`), so it comes before `loadedResourceFileName`. The first named
 * binding of a resource in document order wins; a binding without a name gives none. The Python writer reads the same
 * names (`_binding_names` in gbdraw/session_migration.py).
 * @param {unknown} bindings `webFiles.bindings`.
 * @returns {Map<string, string>} Resource ID -> name.
 */
export const boundResourceFileNames = (bindings) => {
  /** @type {Map<string, string>} */
  const names = new Map();
  /** @param {unknown} value */
  const visit = (value) => {
    if (Array.isArray(value)) {
      value.forEach(visit);
      return;
    }
    if (!value || typeof value !== 'object') return;
    const { resourceId, name } = /** @type {{ resourceId?: unknown, name?: unknown }} */ (value);
    if (typeof resourceId === 'string' && typeof name === 'string' && name && !names.has(resourceId)) {
      names.set(resourceId, name);
    }
    Object.values(value).forEach((item) => {
      if (item && typeof item === 'object') visit(item);
    });
  };
  visit(bindings);
  return names;
};

/**
 * The name Load gave each file of a drawing's committed request, by resource ID: the drawing's own Web file binding
 * name, else its original name, else its stored name without the "<ID>-" prefix (Python's `loaded_resource_names`).
 * Save keeps it (`keepCommittedReadNames`), and a run of the committed request stages each file under it, as the
 * depth reader reads a file's format from its name.
 * @param {ResourceEnvelope} committed
 * @returns {(id: string) => string}
 */
export const committedResourceReadNames = ({ webFiles, resources }) => {
  const given = givenResourceFileNames(webFiles);
  return (id) => given(id)
    || storedResourceFileName(id, /** @type {{ readonly name?: unknown }} */ (resources[id]).name);
};

/**
 * The name a drawing's Web files give each resource, by resource ID: its binding name, else its original name, as
 * stored; '' for a resource they do not name (a file the Web made, which `committedResourceReadNames` names by its
 * stored name). The Source recipe names an input file by it.
 * @param {Readonly<Record<string, unknown>> | null | undefined} webFiles
 * @returns {(id: string) => string}
 */
export const givenResourceFileNames = (webFiles) => {
  const bound = boundResourceFileNames(webFiles?.bindings);
  const originalNames = isPlainRecord(webFiles?.resourceOriginalNames) ? webFiles.resourceOriginalNames : {};
  return (id) => bound.get(id) || originalResourceFileName(originalNames, id);
};

/**
 * A request's resources with the Web file bindings of its drawing (absent for a draft projection): what a run stages.
 * @typedef {{
 *   readonly webFiles?: Readonly<Record<string, unknown>> | null,
 *   readonly resources: Readonly<Record<string, unknown>>
 * }} ResourceEnvelope
 */

/**
 * `committedResourceReadNames` of each resource of an envelope, by resource ID: the names every render and helper run
 * stages the envelope's resources under (`resourceNames`), so a resource without a File is read by the name Load gave
 * its file (OV-4149). A value that is not a descriptor gets no name; the staging refuses it.
 * @param {ResourceEnvelope} envelope
 * @returns {Readonly<Record<string, string>>}
 */
export const committedResourceReadNameMap = (envelope) => {
  const readName = committedResourceReadNames(envelope);
  return Object.fromEntries(Object.entries(envelope.resources)
    .filter(([, descriptor]) => isPlainRecord(descriptor)).map(([id]) => [id, readName(id)]));
};
