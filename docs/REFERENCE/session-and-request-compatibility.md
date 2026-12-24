[Documentation home](../DOCS.md) | [Tutorials](../TUTORIALS/README.md) | [Technical documentation](README.md) | [FAQ](../FAQ.md)

# Session and request compatibility

Current writers emit session version 51 and canonical `renderRequest` schema 10.
A Session is one `.gbdraw` file (see [The Session file](#the-session-file)).
Session 51 lists the drawings of a project in `drawings`. The Web app and Python
read a Session 46–50 into drawings themselves; a Session 27–44 is converted by
Python, once, at Load (the Web app waits for it); a Session 45 is not read.

| Persisted format | Current writer | Accepted by current readers |
|---|---:|---|
| gbdraw session | 51 | 27–33, 39–42, 44, and 46–51 |
| Canonical `renderRequest` | 10 | 1, 2, 5, 6, 7, 8, 9, and 10 |
| Web file bindings | 2 | 1; 2 in sessions 41–42, 44, and 46–51 |

## The Session file

A Session is one ZIP file named `<title>.gbdraw`. Its first entry,
`gbdraw-session.json`, holds the settings and results (a Session version 51
document without input bytes). Each input file is one entry,
`resources/<id>`: a gzip input is stored as it is, any other input is
compressed. `unzip -l file.gbdraw` lists the contents. To edit the settings by
hand, unzip the file, edit `gbdraw-session.json`, and zip it again.

- **Writing.** The Web app's **Save Session**, the Python function
  `save_session_document`, and the command line's `--session_output` and
  `--save_session` write only this file. The command-line default name is
  `<prefix>.gbdraw` (with `-o prefix`), otherwise `<svg stem>.gbdraw`, otherwise
  `gbdraw.gbdraw`. An output name that ends with `.json` or `.json.gz` (in any
  case) is refused before anything is written: "A Session is saved as a
  .gbdraw file. Use a name that ends with .gbdraw, not .json or .json.gz:
  {path}". Another name, such as `.zip` or none, is written as given.
- **Reading.** The web app (Load), `gbdraw render --session`,
  `gbdraw circular --session`, `gbdraw linear --session`,
  `load_session_document`, and `materialize_session` decide by content, not by
  name. They open a container file of any name and the older JSON Sessions 27–33,
  39–42, 44, and 46–50, plain or gzip. A JSON Session of version 51 never
  shipped and is not opened: Python says "A Session version 51 file must be a
  .gbdraw file, not JSON: {path}", and the web app says "Load a Session file
  that this version of gbdraw supports.".
- **Damaged files.** A container that is incomplete or damaged is refused with
  "This file is not a gbdraw Session: it is incomplete or damaged."; a ZIP file
  without `gbdraw-session.json` with "This file is not a gbdraw Session: it has
  no gbdraw-session.json.". A container whose `gbdraw-session.json` is a Session
  older than version 51 was never written by gbdraw and is refused: Python says
  "Unsupported session version: {version}.", and the web app says "Load a
  Session file that this version of gbdraw supports.".
- **Python API: input bytes stay beside the document.** A `SessionDocument`
  keeps its input bytes in `document.resources`, not in `document.to_dict()`.
  To load an edited mapping again, pass the resources too:
  `load_session_document(mapping, resources=document.resources)`, or save and
  load the `.gbdraw` file. Without them, gbdraw refuses the mapping with
  "Canonical resource '{id}' has no bytes: pass resources=document.resources
  with a document's to_dict(), or save and load the .gbdraw file.". A mapping of
  version 51 whose resources hold base64 data is a JSON Session 51 and is
  refused with "A Session version 51 file must be a .gbdraw file, not JSON:
  <mapping>".
- **Older gbdraw.** gbdraw 0.14.5 and older cannot open the file: Python says
  "Not a valid JSON session file: {path}", and the web app says "This file is
  not a gbdraw Session: it is not valid JSON.". Version 51 Sessions open in
  v0.15.0 and later.
- **Converting an older Session.** `gbdraw render --session old.json.gz
  --session_output new.gbdraw` writes the older Session as a container file.
- **Size.** The inputs of a container Session have no size limit on the command
  line and in Python. The web app limits only `gbdraw-session.json` to 512 MiB.
  Older JSON Sessions keep the limits of 200 MB for the file and 512 MB after
  decompression.

[Session and request structure](#session-and-request-structure) has the JSON
Schema files and diagrams of both formats.

Session 50 stores the Linear **wrap length** (see
[Linear wrap length](#linear-wrap-length)): the Linear slice's form key
`linear_wrap_length` and the config leaf `canvas.linear.wrap_length`. gbdraw
0.14.4 and earlier refuse the form key and draw a stored config leaf on one row
without a message, so a Session that holds a length is a Session 50 file.
Session 50 also stores **Italic gene names** in each slice
(`modes.<mode>.config.adv.italic_gene_labels`); on is saved in the render
request as `labels.<mode>.italic_gene_labels: true`, and off is left out of the
request. A Session up to 49 loads with upright gene names.
Session 50 also stores the **identity colour scale** in each slice
(`modes.<mode>.config.adv.identity_scale`, `null` or `[MIN, MAX]`); a set scale
is saved in the render request as `objects.blast_match.identity_scale`
(Linear) or `objects.conservation.identity_scale` (Circular), and no scale is
left out of the request. A Session up to 49 loads without a fixed scale.
gbdraw 0.14.4 and earlier refuse a Session 50 file.
Session 51 keeps these three values in each drawing (`config.form.linear_wrap_length`,
`config.adv.italic_gene_labels`, `config.adv.identity_scale`, and the config leaf
`canvas.linear.wrap_length`); reading a Session 50 moves each slice's values there.
A Session 51 drawing's stored config also holds the **figure size** leaves
`canvas.figure_width` and `canvas.figure_height` (`"auto"`, or a length such as
`"180mm"`; see [Figure size and PNG DPI](output-formats-and-export.md#figure-size-and-png-dpi)).
The Web app keeps them in each drawing's `config.form.figure_width` and
`config.form.figure_height` (`null` for Auto) and writes a set side as the leaf.
A Session without the leaves reads as auto.
A Session 51 Circular drawing whose record is drawn in one window across the origin of a circular record (a start
after its end, such as a Session the Python API saved with `RecordWindow(16000, 100)`) keeps that window in
`config.form.circular_windows`; the Web app shows it read-only under Region and draws and saves it unchanged. A
Session without the key reads as no such window.
A Session 51 Circular grid or batch drawing keeps the crop of each record that a command line records table or the
Python API gave it in `config.form.circular_record_ranges`; the Web app draws those records cropped, and Generate and
Save keep the crops, and `config.form.circular_range_fields_record` names the record whose crop the one-record crop
fields hold. A Session without these keys reads as no such crops.
These five form fields are Session 51's: a Session 46-50 that holds one in a drawing's slice is refused by the
command line and the Python API, and the Web app loads it without that field, listed in the Load dialog.
A Session 51 drawing records whether the user reordered its Legend (Move, Sort A-Z or Z-A, or Keep both, which
lists the new row right after the row whose name a feature takes) in `editorState.legend.orderEdited`; Default order
clears it. A Session without the key reads its Legend rows as before:
their order is the user's when it differs from the default order of the saved Legend. The key is Session 51's, like
the five form fields above.
A Session 51 Linear drawing keeps the raw LOSAT file names typed on the window pairs of a pair of records (a record
drawn in several windows) in that pair's `config.linearComparisonPlan` edge, as `windowLosatFilenames`, keyed by the
window pair. A Session without the key reads as no typed names: each window pair takes its default name, the pair's
name with the window numbers (`A.B.losatn.w2.tsv`), which the command line's `--losat_output_dir` also writes. The
key is Session 51's: the command line and the Python API refuse a Session 46-50 that holds it, and the Web app loads
such a file without it, listed in the Load dialog.
Each record of a Session 51 drawing's saved track-slot geometry
(`runMetadata.trackSlotGeometry.records[]`) also carries its `recordKey` and its
`axis` (with `axis.source.isCircular`, whether a selected span may cross the
record's origin), which the Web app's **Select region** reads. A saved Result without them
(written before they existed) loads as before; Select region stays off with the
reason "Generate to enable region selection" until the next Generate.
The `axis` of either mode may also give, in `drawnMiddles`, the middle of the drawn
extent of each feature with more than one part, by which a click and Shift+click
range selection orders that feature.
A region annotation's style in a Session 51 request may hold a **gradient**
(`style.gradient`: `startColor`, `endColor`, `direction`, `forward` or
`reverse`, and, for a region over a part of its query, `queryStart` and
`queryEnd`, fractions from 0 to 1), which a `band` or `highlight` mark draws
along the region in place of its fill; Sequence search writes it for the gradient by query position. A style
without one is written as before, without the key, and reads as no gradient.
A set that Sequence search wrote has `keepHighlightOverlay: true`: its highlights are drawn in front of the
feature track, covering the features, also with a custom track stack that names no slot for the set. Other sets are written as before,
without the key. Each row Sequence search wrote has a `strand` (`"+"` or `"-"`, on the record's source): when the
feature track separates the strands, the hit covers that strand's lane. Other rows are written as before, without it.
gbdraw 0.14.5 reads Sessions up to 50 and so never meets these keys.
A Session 51 drawing also stores how its depth and GC Percent axes are labelled
(`config.adv.depth_axis_labels` and `config.adv.gc_content_axis_labels`, `"range"` or `"numbered"`), and its
request's `configOverrides` state the leaves `objects.depth.axis_labels` and `objects.gc_content.axis_labels`. A
Session, request, or stored config without them was written before the setting existed and drew a number on each
large tick, so it loads and replays with **Numbered Ticks** on.
A Session 51 drawing also stores how its GC content and GC skew tracks are drawn
(`config.adv.gc_content_style`, `gc_content_baseline`, `gc_content_negative_color`, `gc_skew_style`, and
`gc_skew_baseline`; Web: **GC Content Style**, **GC Content Baseline**, **GC Content Negative Color**, **GC Skew
Style**, and **GC Skew Baseline**). Its request's `configOverrides` state the leaves `objects.gc_content.style`,
`objects.gc_content.baseline`, `objects.gc_content.negative_color`, `objects.gc_skew.style`, and
`objects.gc_skew.baseline` only when they differ from the defaults, so a request at the defaults is written as before.
A Session, request, or stored config without them reads as the defaults (**Area**, an **Auto** baseline, the track color)
and draws as before, except that a GC content percent axis whose minimum is below 0 now closes its area at 0 % instead of at the axis bottom. The Session and request versions do not change.

Session 49 stores the Circular **Show Definition** setting in each Circular
slice (`modes.circular.config.adv.show_definition`). Off is saved in the
render request as `objects.definition.circular.show: false`; on is left out
of the request, as earlier writers left it. An older Session reads it as on and
draws as before. gbdraw 0.14.3 and 0.14.4 write Session 49; gbdraw 0.14.0 to 0.14.2 read
Sessions up to 48 and refuse a Session 49 file. Session 51 keeps the setting in
each Circular drawing's `config.adv.show_definition`; reading a Session 49 moves
it there.

Sessions 48 and 49 store the saved protein results (LOSATP tables, Similarity groups,
Collinear blocks) of a reverse-complemented Linear record in the record's
search frame, as it stores comparison tables. Sessions 46 and 47 stored them
after the reverse complement. A replay of an older Session draws as before,
and a re-save or `upgrade_session_document()` writes the current Session. A saved result
that matches neither strand of its record is still drawn, but the Session
cannot be saved as 48 or later (`SessionConversionError`); generate the comparison
again.

Session 48 also records which rows, colors, and Blacklist words each file card
of the Web app loaded, so **Remove** on the card takes back only that file's
effect. In an older Session, Whitelist and Priority rows read as rows added by
hand, and Remove keeps them; Specific rules rows that came from a rules file
were marked so already, and Remove takes them back. Rows that a built-in
**Preset scheme** added count as yours, and Remove keeps them; an older Session
stored them like a rules file's rows, so there Remove takes them back. In a Session 48 or later that the
CLI or the Python API writes, the settings read from its color, priority,
and whitelist files count as those files' cards. `--label_blacklist` takes
keywords, so a CLI Session records it as keywords only; a CLI Session written
by gbdraw 0.13.0 stored an existing path given to it as a Blacklist File, and a
CLI replay keeps that card.

A Result saved by gbdraw 0.12.0 to 0.13.0, or by the web app from 2026-06-18 to
2026-07-19 (Sessions 27 to 32), names each
comparison match by `data-gbdraw-pairwise-match-id`. The web app renames it to
`data-gbdraw-match-id`, the only name gbdraw writes now, when it loads such a
Session, so match popups and selection work as before.

The palette `herbal_garden` was named `hearbal_garden` through gbdraw 0.14.2.
`-p/--palette`, `FeatureOptions(palette=...)`, `ColorOptions`, and a Session or
request that names `hearbal_garden` draw `herbal_garden`, and a Session that the
CLI or the Python API saves names `herbal_garden`; a CLI Session keeps the
command line as typed. The web app loads the drawing's palette and a queued
palette as `herbal_garden`. Until the next **Generate**, a Session it saves
keeps the former name in the palette of the shown Result and in its render
request; both still draw `herbal_garden`.

After gbdraw 0.14.4, a file that starts with a UTF-8 byte order mark reads its
first record; before, the mark hid that record. A Session saved by gbdraw 0.14.4
or earlier with such a multi-record file stored record indexes counted without
that first record, so each saved index now points one record earlier.

Two Collinear values were removed after gbdraw 0.14.4. The merge orientation
`either`, which drew as `strand`, reads as `strand` with no change to the
drawing. The anchor mode `one_to_one` (or a spelling of it such as `top1`)
reads as `rbh`: the web app lists the change when it loads the Session, and
the CLI and the Python API log a warning. Collinear similarity-group inference
is now off by default on every surface; a Session, request or recorded command
that names Collinear without it replays with inference on, as it was drawn.

Session 44 documents written with canonical request schema 7 or 8 remain
readable. Current saves promote that request to schema 10 and the Session to 51,
and keep the saved preview until the next Generate. Schema 9 adds
`diagramOptions.featureOverrides` (see
[Feature identity overrides](typed-requests.md#feature-identity-overrides));
a schema-8 request reads as one without overrides.

Request schema 10 writes the spans of a record as `windows`, a list of
`{start, end, reverseComplement, column}` in source coordinates, in place of
the single `region`; a crop names its record in the record's `selector`. A
record with several windows draws each as its own part of one Linear row,
leaving out the interval between them; `column` places those windows, and a
record drawn as one part keeps its column in `presentation.gridColumn`. A
schema 1–9 request reads its `region` as one window, and its region's selector
as the record's. A `region` with a key other
than `selector`, `start`, `end` and `reverseComplement` is refused at Load, as the command line
refuses it.

Request schema 10 may also hold `diagramOptions.featureDensityTracks`, the
feature density tracks of `--feature_density_track` and
`--feature_density_table` (see
[CLI Reference](../CLI_Reference.md#--feature_density_table)); a request
without it draws none. The Web app keeps a loaded Session's tracks in each
drawing's `config.adv.feature_density_tracks`, draws them again at Generate,
and saves them. Its track stacks take `feature_density` rows, each naming a
track by id, and its Source recipe writes the tracks as
`--feature_density_track` words. Use custom stack builds a stack that no
Session saved with a row per track after the features row; it adds no row to
a stack you changed. Its Feature density section edits the tracks, and the
track switches show how many the drawing has. Each track of the request holds
`empty` (`draw` or `omit`); a Session saved by a development build before
`empty` existed does not load (no released version wrote these tracks).

Each `diagramOptions.depthTracks` entry of request schema 10 may also hold
how its series is read and drawn: `format`, `agg`, `style`, `negativeColor`,
`baseline`, `minValue`, `maxValue`, and `unit`, the fields of
`DepthTrackInput` ([Typed requests](typed-requests.md#depth-tracks)) and the
`--depth_track_*` options of the same names. A writer writes each key only when
it differs from its default, so a track drawn as before is written as before;
a request or Session without them reads each track with the defaults and draws
as it did. An entry with any other key is refused.

The settings of a LOSATP search (`generatedProteinComparison`) in request
schema 10 may also hold `proteinBlastpMatchExtent`, the match extent of
`--losatp_match_extent` (Python `losatp_match_extent`): a writer writes it only
for `hsp`, so a `cds` request is written as before, and a request or Session
without it draws each Pairwise match over both whole CDSs. A request with any
other value, or with `hsp` beside Similarity groups or Collinear results, is
refused.

A record of request schema 10 may also hold `sourceRecordIds`, the ID of every
record of the file it was read from. The command line writes it when a Session
holds only the records a Circular grid or batch drew of a multi-record file, and
the Python API on each record that `read_genbank()`, `read_gff()` or
`read_fasta()` read from a multi-record file (the Session holds such a record as
read, not its file), so a replay reads the file's other records as part of the
input, as the drawing did (a Depth file that names only an undrawn record draws
no track). The Web
app keeps it for such a Session: after Load, Generate and Save write it again on
the records that read the stored file, so the figure reads the same input. A
request or Session without it reads the records its resources hold as the
input.

Request schema 10 also writes `diagramOptions.conservationFastaFiles` as one
list of file references per similarity ring: the files of the ring's
comparison genome in the listed order, or an empty list for a ring without
one. A schema 1–9 request wrote one reference or `null` per ring; it reads as a
ring of that one file or a ring without a comparison genome.

Request schema 10 stores a BLAST table given in `--comparisons_table`, or as a
Python `LinearComparison`, as a nucleotide comparison table (`nucleotideBlast`);
`precomputedProteinComparison` holds protein tables, and a table bound to
features that holds no protein matches with `proteinMatches: false`. A
`nucleotideBlast` entry stores the name of the file the user gave
(`sourceName`, null for a LOSAT result), so `gbdraw render --session`, the
Python API and the web app name a comparison as the first drawing did, also
after the web app loads the Session and saves it again. A request of schema
2–9 that stored such a BLAST table as `precomputedProteinComparison` (gbdraw
0.14.0 to 0.14.5) still reads it as a nucleotide table, in `gbdraw render
--session`, the Python API and the web app alike, and saving the Session again
stores it in the new form; its LOSATP protein tables still read as protein
comparisons. A comparison stored without `sourceName` is named from its stored
file name.

A schema-10 Linear request's `layout.recordGapPx` may be `null`, the
default (Auto) record gap: 24 px, narrowed in a row whose gaps would take more
than 25% of its width. A number is a gap you set, drawn as set; a row
that cannot hold it is refused. A schema 1–9 request, and the
`config.linearRecordLayout.recordGap` of a Session 50 or older, stored the gap
the figure drew: it reads as set, so the figure stays as it was.

A schema-10 Circular request may also draw its records one after another
on one circle: `layout.recordLayout` is `"one_circle"` and
`oneCircleGapDegrees`, `oneCircleMinLength` and `oneCircleRecordBand` hold
its settings (`gbdraw circular --one_circle`). They are written only for one
circle; a request without them draws the grid. A schema 1–9 request with
these keys is refused. The web app keeps them in each drawing's
`config.adv.circular_record_layout`, `one_circle_gap_degrees`,
`one_circle_min_length` and `one_circle_record_band`, and writes them into the
request at Generate and Save.

The Python reader (`gbdraw ... --session` and the Python API) checks a
schema-10 request against `describe_canonical_request()`: it refuses a key
outside it, such as an older writer's `depthTrack*` input, and a value of
another kind, such as `true` or `false` where a number belongs. At every
request schema it refuses `conservationTableFile` and `comparisonTableFile`
(a table is stored as a resource); anything but text (or `null` where a
field is optional) at an annotation id, label, legend label, selector key or
value, fill,
`generatedProteinComparison.mode`, `conservationReference` or
`pairwiseMatchStyle`; and anything but `true` or `false` at `wrapsOrigin` or
hatch `cross`. From schema 9 it also refuses another case, outer spaces or
`""` in these three names, and the five comparison mode settings
(`collinearityUnitMode`, `collinearityAnchorMode`, `collinearitySearchScope`,
`collinearityColorMode`, `orthogroupMembershipMode`) hold one of their names;
older schemas also read another case, outer spaces, `-` for `_`, an alias, or
`""`. An annotation `lane`, `start` or `end` may hold a fraction, which reads
as its integer part. Writers store a track slot's `renderer` and `side` as
names, and the reader still reads another spelling. For a form listed here
that earlier versions read, the reader's message names the refused path. The
Web app still loads a Session that holds such a form; until the Web repairs it
at Load, Generate and any re-render of the stored request (label reflow,
alignment, record transform) show "An input value is invalid"
(`INPUT_INVALID`, field `schema`).

Session 51 holds a project and its list of drawings. The project keeps
`format`, `version`, `createdAt`, `title`, `resources`, `ui` (with
`ui.activeDrawingId`, the drawing that opens), and `legacyArtifacts`. The
project's `ui` holds only `activeDrawingId` and the app-level view
(`autoLabelReflow`, `downloadDpi`, `featurePanelTab`, `losatExecution`,
`paletteInstantPreviewEnabled`, `richFeaturePopup`), and its `webFiles` only
`resourceOriginalNames`. The command line and the Python API refuse another key
there; the Web app's Load leaves it out and lists it in the Load dialog. Each
entry of `drawings` is one drawing in tab order: its `id`, `name`, and `mode`
(`circular` or `linear`), and its own request, Results, settings (`config`),
per-feature edits (`features`), editor state, view (`ui`), file bindings
(`webFiles`), and saved LOSAT results. A project may hold several drawings of
one mode. A drawing's `ui` never holds a project `ui` key, `mode`,
`cInputType`, or `lInputType`, and may hold any other key; its `webFiles` holds
`bindings` and its own mode's request metadata only (a Circular drawing never
holds `linearRecordMetadata`). The command line and the Python API refuse
another key in a drawing too; the Web app's Load leaves it out, lists it in the
Load dialog, and loads the rest of the drawing. A refused drawing `ui` key that
holds nothing (`null`, `[]`, `{}`) is left out without a line in the dialog;
any other key left out, in a drawing's `webFiles` or the project's `ui` or
`webFiles`, gets a line whatever it holds. The top-level `modes`,
`otherModeResult`, `renderRequest`, `results`, `config`, and `features` of
Sessions 46 to 50 are not part of Session 51. Reading a Session 46 to 50 moves
each mode's part into its own drawing.

Each record of a drawing's request names its source by `kind`: `genbank` (a
GenBank/DDBJ file, `resourceId`), `gffFasta` (a GFF3 file and its FASTA,
`gffResourceId` and `fastaResourceId`), or `fasta` (a FASTA given without GFF3,
`fastaResourceId`). The `fasta` kind is new in Session 51 and adds no request
schema; its records have sequence and no features, and their topology is
unknown until a Circular record setting says otherwise.

Sessions 46 to 50 keep the Web app's settings and edits of each diagram mode in its
own slice, `modes.circular` and `modes.linear`:

- `config`: the draft configuration.
- `features`: the per-feature edits.
- `editorState`: the Legend edits and per-feature strokes.
- `ui`: the mode's layout, padding, and pending palette.

A field missing from a slice reads as that mode's default. A Session 46 to 50 rejects
the top-level `config` and `features` of Sessions 44 and older. Reading an
older Session splits its draft into the two slices. A Session that the CLI or
the Python API writes from a request has no slices; a CLI re-save keeps or
splits the source's draft.

Sessions 47 to 50 store each slice's Legend color and stroke edits
(`editorState.legend.colorOverrides` and `strokeOverrides`) under the row's
key: the caption gbdraw drew for the row (`originalCaption`), not the name the
row shows. Two rows can then show one name and keep their own edits. Session 46
stored these edits under the shown name. Reading a Session 46, or an older
Session, gives each row the edit that Session 46 applied to it. An edit stored
under a renamed row's shown name moves to that row's key. When several rows
show that name, the first listed row takes the edit, and a deleted row only
when no listed row shows it. An edit stored under the original caption of a
renamed row that no row shows any more stays on that row, where Session 46
applied it. When two edits reach one row, the one Session 46 applied last is
kept; a stroke takes its color and its width each from the last edit that sets
it. The Web app, a CLI re-save, and `upgrade_session_document()` read
these edits the same way.

Sessions 46 to 50 store the per-feature edits (Feature visibility, Label visibility,
and label text) in each slice's `features.featureOverrides`. There is one row
per original-source feature, named by `recordKey` and `biologicalFeatureId`, as
in the request. Feature placement drafts and the `featureIdentity` targets of
annotations made from selected features are kept per mode the same way. Both
modes can use the same record key, so a request carries only the rows and
targets of its own mode. A row keeps the record key of the view it was last
drawn in; the next Generate that draws the record under another key moves the
row to it, so a Session saved by 0.14.2 or earlier keeps its edits when the
view changes. The feature catalog is schema 6. It records the
selector values each drawn feature had (`drawnSelector`) and holds no
sequence: the Web app reads the bases of a feature or a comparison match
from the Session's input files when it shows them. A Session 46 to 50 stores
catalog schema 5 with the sequences; Load drops them and reads them again
from the input files, and the next Save writes schema 6. An exported
Interactive SVG still holds the sequences.

When you load an older Session, the Web app moves its per-feature edits onto
the features they name:

- A Session 44, or a Web Session 31–33, keys its edits by rendered feature ID.
  A rendered ID in the saved feature catalog names its feature. Otherwise a
  copy or record suffix is removed when exactly one feature remains.
- A Session before 40 is matched through its GenBank sources, read again with
  their crops and orientations (the drawn hash and record position of each
  rendered ID). Without readable sources, it is matched through its saved
  feature metadata, for records drawn without a crop or reverse complement.
- If the Web app's diagram runtime cannot start or fails while reading the
  sources, the Load fails and keeps the current Session.
- A CLI re-save and `upgrade_session_document()` read the sources again the
  same way. When a source cannot be read, they use the saved feature metadata,
  without the Web app's fallback to the features of the saved SVG.
- An edit that names no feature is dropped, and the Web app lists how many
  before it loads the Session.
- An older Feature visibility edit that hid every feature with its hash (each
  copy of a duplicated record) now applies to the edited feature only; the Web
  app lists how many before it loads the Session.
- Each moved edit goes to the slice of the mode of the Session's diagram. A
  Feature placement draft of a Session 41–44 goes to the slice of its lane
  side's mode. A Main placement, which reached requests of both modes, goes to
  both slices.
- An annotation target `hash=<hash>` of a Session 40–44 moves to a
  `featureIdentity` target in the Session's mode only when its record is drawn
  without a crop, reverse complement, or rotation and the hash names exactly
  one feature of the saved catalog, in that record. The Web app reports how
  many moved, and every other target loads unchanged.
- Since 0.14.0, `hash=` names a feature by its hash in its source record.
  Sessions up to 44 matched it against the drawn feature. On a cropped or
  reverse-complemented record, their Web app wrote drawn hashes in two places:
  the `hash` specific color rules of **This feature only** (release 0.13.0 wrote
  the rendered ID, with its `_record_<n>` suffix), which the request's color
  table repeats, and the `hash` rows of the request's label override table,
  which name a label text edit of a feature without a unique qualifier by its
  rendered ID.
  - Load and `upgrade_session_document()` give each such color rule the source
    hash of the features the saved diagram drew with it, through the saved
    catalog or the sources read again. `--session` replay does the same for the
    color and label override tables of the request.
  - A value whose features have its own hash as source hash, on a record drawn
    without a crop or reverse complement, stays as saved.
  - A value that names features of several source hashes is kept; the Web
    app lists how many before it loads, and the CLI reports how many. So is a color rule of a record drawn
    cropped or reverse-complemented that the CLI cannot read: the Session that
    `--session_output` writes for a `--session` replay does not read the
    sources of a Session 31–39 again, and no CLI path reads those of a Session
    27–30.
  - The Feature visibility rows, the draft's label override rows, and the
    `hash=` annotation targets of these Sessions hold source hashes or values
    a user typed. They load as saved and now match the feature with that
    source hash on every record.
  - A label whitelist row that the former **Whitelist only** action wrote for a feature without
    a unique qualifier holds its rendered ID and is not renamed either.
- A catalog of schema 3 or 4 reads as schema 6 without selector values until
  the next Generate. A feature whose rendered ID carries its source hash was
  drawn with its source coordinates, so its source values serve until then.

An older CLI Circular batch or grid Session stored a cropped or
reverse-complemented record as drawn, so its `--session` replay gives those
features the hashes of the drawn copy, not of the original source record. A
Session the CLI writes now stores such a record as the record it was read
from, with its range or Reverse (see [What a session preserves](#what-a-session-preserves)).

In a Session of any version, the Web app reads a Legend entry color with the
[Default colors](input-formats-and-tsv-schemas.md#styling-tables) forms. An
entry whose color is outside them is dropped, and the Load dialog names it.

Legend names are numbered when the legend is drawn, by the rule under
[Feature presentation](palettes-feature-rules-labels-shapes-and-tracks.md#feature-presentation),
and two readings keep older files usable:

- A specific color rule's caption that ends in its own rule's color ID, such
  as `Packaging [#ffe700]` on a rule colored `#ffe700`, is read without that
  ID, from a saved Session and from a color table file, also when you typed
  that name yourself. The Web app, the CLI `--session` replay, and the Python
  Session readers read it so in a Session of any version.
- Release 0.13.0 drew two tracks with one legend label as `Coverage` and
  `Coverage (2)`. Its Sessions load, and their legend row edits stay on the
  rows of the same tracks. The rows are now drawn `Coverage (1)` and
  `Coverage (2)` when their colors differ. With equal colors they are one
  `Coverage` row, and the edits saved for the second row are not used. Two
  GC content tracks always have equal colors.

A Session 46 to 50 can also hold `otherModeResult`: the Result set of the diagram
mode that the top-level set does not draw (Circular or Linear), written when
both modes have a Result. Its `renderRequest`, `results`, `editorState`
(`featureCatalog`, `alignmentResetReceipt`, and the Result's generated Legend
order, colors, and stroke defaults), `ui`, `runMetadata`, and `cliInvocation`
mirror the top-level fields; its request names resources in the top-level
`resources` table. It needs a top-level request of the other mode and at least
one Result, so a settings-only Session cannot hold it.

## Loading a file that cannot be fully restored

The Web app reads a Session or an older configuration file as far as it can.
Before any setting, Result, input file, History entry or screen changes, it
shows one **Load this file?** dialog that lists the values it will drop, replace
with a default, not use, or read with another meaning:

- settings their reader cannot use, named by their place in the file and the
  value used, for example `modes.circular.config.adv.depth_tracks[0].height`.
  A label, file name, ID or other free text is named by its place only. A
  configuration file loads over the current drawing, so a settings group
  (`form`, `adv`, `losat` or `circularConservation`) that is not an object, a
  value of another kind inside one, and `rules` or `whitelist` that is not a
  list (such as `"form": 5`) are not used: the drawing keeps its value, and
  the row names that value or says that the drawing keeps its current value;
- Legend positions outside the diagram mode in the saved layout preferences
  or a saved Result, with the position used;
- Legend entries with a color the app does not accept or that repeat an
  earlier entry, and Legend edits that a later edit or a renamed row replaces;
- per-feature edits and `hash=` values as listed above;
- joined or dropped table rows;
- Depth rows of the drawing's track stack that name a Depth series the drawing
  does not have; they are turned off and no longer name it. A track stack
  that cannot be read is read as the default stack. A slot value that cannot
  be used is left unset or read as its default, and an axis index outside the
  stack is read as the nearest place in it;
- Legend and stroke edits, original Legend colors and the Legend order of a
  saved Result that cannot be read;
- input file entries (a binding or a stored file) that name a file the Session
  does not hold or cannot read. A comparison sequence file or a Depth file
  keeps its place empty, so no later file changes series or track. A Circular
  comparison series whose BLAST table cannot be read is left out with its
  sequence files, with a row that names the series; the other series keep
  their own files and names (a Session 27–30 draft without series names its
  rings by `labels`, by place, so the left-out ring's label goes with it). A
  Linear comparison whose BLAST TSV cannot be read loads without that file,
  as after removing the file from its pair card;
- parts of the Session file that Load cannot read, each named by its place:
  the saved Results, the feature list and edits of the saved diagram, the
  stored input files, the saved diagram of the other mode, or the settings of
  a drawing; and fields that a Session of that version never held, such as
  `modes` in a Session older than version 46 or an unknown top-level key;
- feature information that cannot be restored.

Rows of per-feature edits, Feature visibility edits, `hash=` values, and
feature information give a count or a statement, not a place in the file. Legend entry rows name the entry, and table rows name the
table and its lines. A Session of version 44 or older keeps a setting that
both diagram modes read in one place, so such a setting it cannot use is one
row (`config.adv.label_rendering`); a Session of version 46 or later keeps each
mode's settings in its own place, and each place is a row
(`modes.circular.config.adv.label_rendering`, `modes.linear.config.adv.label_rendering`).

The dialog shows at most 12 lines, the last one with the number of the rest,
and says that Save Session afterwards writes the current format. Load reads
each version of a Session against the fields and values that version can hold,
and lists every value it drops or replaces. One reading still keeps a value as
stored: an unknown text value of `track_type`, `scale_style`, `labels_mode` or
`show_labels_linear`, in a Session or a configuration file, because the
request format gives them no fixed list of values to check against.

- **Load** loads the file. **Cancel** changes nothing. The file itself is
  never changed.
- No dialog opens for a reading that keeps the meaning (an older format,
  capitals, outer spaces, an alias, a number stored as its text, or a blank
  number, such as a cleared number field, which reads as the field's default
  in a Session and in a configuration file), a name that an earlier gbdraw
  wrote and that the Session now keeps elsewhere, or a value that had no
  effect on the figure: a cache that the next comparison or Generate computes
  again (the LOSAT caches, the protein identity manifest), run notices and
  annotation warnings that no longer match the saved Results, an empty value
  (`null`, `[]` or `{}`) of an optional part, a stored input file that nothing
  names, a Session 46 Legend edit that a later edit of the
  same row overwrote, a pending palette that Instant Preview drops, a name or
  description edit of a similarity group the saved Result does not have, a
  setting of the other diagram mode, view state such as zoom, or a value
  another stored value replaces. A file that loads without a loss, such as
  every Gallery Session, opens none.
- A Depth series without a Depth file loads as saved, and so does a Depth row
  the app keeps when you remove a Depth file (a row with its own size or
  position). Save Session before the first Generate of a mode leaves such an
  enabled row out of the saved render request, as it draws nothing; the
  Session's settings keep the row, and Generate still stops on its row issue.
- The **Replace the current work?** question, asked when there is unsaved
  work, still comes first, before you choose the file. The question about a
  Session font that is not available (see [Fonts](#fonts)) comes after
  this dialog, so **Cancel** here loads no font either. The notice of `hash=` annotation targets moved to
  the feature they name, the notice of a loaded configuration file, and the
  **Comparisons** card notices still follow the load.

### Saved diagram settings that cannot be read

Load reads the saved diagram's settings (the stored render request of request
schemas 5–9 and the other diagram mode's saved result) through one reader and
checks them against the request description as the command line and the
Python API do. A text pattern there, such as a record key or an annotation
color, counts the characters Python counts as spaces: U+001C to U+001F and
U+0085 are spaces, and the byte order mark U+FEFF is not. What it cannot use
is repaired instead of refused, and each repair is a row in the dialog:

- an unknown setting is dropped;
- an invalid value is reset to its default or left unset; a Circular track
  slot's inner or outer gap below zero, for example, reads as Auto, and so
  does a number too large to hold (such as `1e400`) in any number setting.
  The CLI and the Python API refuse both;
- an unreadable entry of a list is dropped;
- a part that cannot be read is left out with the settings inside it, or
  replaced by its default when it has one;
- a reference to a file or record the Session does not hold is left out. A
  saved comparison that the **Comparisons** card keeps read-only or asks
  about keeps its record references, which that card reports.

A font size of 0 or less in a Session (feature labels, Legend, scale and
ruler labels, ticks, definition text, plot title, GC content and Depth ticks,
or a Linear Record Labels style such as Name / Species) reads as Auto, the
default size, with the row `Settings: the value "0" (<place>) cannot be used;
its default is used.` `gbdraw render --session`, `gbdraw circular --session`,
`gbdraw linear --session` and the Python API read it the same way and print
that row as a `WARNING:` line. **Generate**, the CLI size options and the
Python options still refuse such a size.

When the saved diagram's settings cannot be read at all (for example, their
`schema` is not an integer), or are missing, the file loads as settings only if it holds the web app's own settings: a Session
of version 42, 44, or 46 to 50 saved by the web app. A row says that the saved
Results, the GenBank, GFF and FASTA inputs, the feature list and the caches
are left out. A Session of version 42, 44, or 47 to 50 written by the CLI or the
Python API, and a Session of version 31–41, has no saved settings that can be
read without them, so it is refused; so is a Session of version 31–41 whose
request names a record file the Session does not hold. A `null` request
reads as a missing one in a file that holds saved Results or a feature list;
in a file without them it marks a settings-only Session. When the settings of the
other diagram mode's saved result cannot be read, that diagram and its Results
are left out, with a row.

A Session 51 drawing holds no saved request or a request of its own mode. The
command line and the Python API refuse a file with a drawing whose request is of
the other mode or is not an object. The web app's Load reads such a request as
one whose settings cannot be read and lists it in the Load dialog with a row of
its own that names the drawing, such as `Saved diagram of the drawing "{label}":
its settings could not be read; that diagram and its Results are left out.` for
a drawing Load does not open, and a row that begins `Saved diagram of the
drawing "{label}": the settings of the saved diagram could not be read.` for the
one it opens. The drawing opens with the settings and input files that the file
saves as its draft, and its saved diagram, Results, feature list and run
metadata are left out. The other drawings load unchanged. A Session 46 to 50
file has no drawings of its own, so its rows name the mode instead, such as
`Saved Circular diagram: its settings could not be read; that diagram and its
Results are left out.` A file whose only drawing holds such a request
loads the same way. A drawing whose file saves no input files of its own, as
the command line and the Python API write it, had them named by its saved
request alone: whether it is the open drawing or another one, Load leaves its
input files out with that request, and its row says so and asks you to choose
its input files again to draw it.

A Session 51 drawing has a name of its own: the command line and the Python
API refuse a file whose drawings repeat a name or have none. A name counts as
none when it is empty or holds only spaces, including separators you cannot
see such as U+0085, and two names are the same when they are equal after case
folding, so "Straẞe" and "Strasse" are one name. The drawing bar's rename
refuses such a name too, and Save then writes a Session that those read. The
web app's Load keeps the first drawing's name, gives a later drawing of the
same name, or a drawing with no name, a free name, and lists each one in the
Load dialog, before the other rows of that drawing, with the row `Drawing
"{label}": another drawing of this Session has the same name; it was loaded as
"{used}".` or `A drawing of this Session has no name; it was loaded as
"{used}".` The rows quote a drawing's name as the drawing bar shows it, so a
drawing with a default name such as "Linear 3" is quoted in the language of
the interface; a repeated name that differs from the kept one only in case is
quoted as the Session spells it. The name the Session stores does not change.
A file whose drawings repeat an ID is refused.

Load checks each drawing's saved Results as the drawing shows them. A saved
Result that its drawing cannot show, such as one without the layout data of
its Legend and title, one that holds a Legend row twice, or one whose canvas
cannot be fitted (no valid `viewBox` in a drawing with Canvas padding or a moved
Legend or title), leaves out that drawing's saved Results, with a row that names the
drawing: `Saved diagram of the drawing "{label}": its saved Results could not be
read or shown and are left out; the drawing keeps its settings.` The same row
lists a drawing's saved Results that Load could not read. The drawing keeps the
settings of its saved diagram and the input files they name, whether it is the
drawing Load shows or another one, so **Generate** in that drawing draws the
diagram again. When the feature information of such a drawing cannot be read
either, no `Features: ... the SVG preview stays ...` row is listed, because no
preview stays; only the row of the left-out Results is. A Session 46 to 50 file has no drawings of its own; its saved
Results that cannot be read are left out with the row `Session file: the saved
Results could not be read and are left out.`, and the saved diagram of its other
mode with the row `Session file: the saved diagram of the other mode could not
be read and is left out.`

The five comparison settings (unit, anchor, search scope, color and
membership) read the same spellings in the web app and in Python in request
schemas 5–8. In a request of schema 9 or later the web app also reads another spelling of
a value (such as `top1` or ` ALL `) as that value, without a row, while the CLI
and the Python API refuse it. Eight search-scope spellings that only the web
app accepted (`adjacent_pairs`, `adjacent_pair`, `neighbor_pairs`,
`neighboring_pairs`, `all_records`, `all_pairs`, `all_record_pairs`, `global`)
are no longer read: in the saved diagram's settings, a generated comparison
that holds one is dropped, with a row; in a Session's comparison settings, the
default is used, with a row. A file that holds `top1` or `legacy` now loads.

When a part of a Session other than its settings cannot be read, Load drops
that part and lists it. A Result that stays but whose feature information
cannot be restored keeps its SVG preview, and **Generate** restores the
feature information. Only the cases below stop a Load.

The Web app refuses these files and shows an error instead:

- A file that is not a container Session and not JSON, including a broken gzip
  file and text that is not UTF-8.
- A file that is neither a gbdraw Session nor a configuration file, including
  a Session without its `format` or `version` and request schemas 3 and 4.
- A Session of version 26 or older (gbdraw 0.11.0 or older, or gbdraw.app
  before 0.12.0). The error says that an older gbdraw saved it.
- A Session of a version this reader does not read, such as the
  development-only Sessions 34–38, 43 and 45. The error names the version and
  the versions this gbdraw reads.
- A Session version or request schema newer than this reader. For a Session,
  the error names its version and the newest version this gbdraw reads.
- A JSON Session larger than 200 MB, or larger than 512 MB after decompression,
  and a container Session whose `gbdraw-session.json` is larger than 512 MiB
  after decompression (see [The Session file](#the-session-file)).
- A gzip file opened in a browser without gzip decompression, or any file in
  a browser without module Workers. A browser feature or Worker that fails
  during the Load also stops it with an error.
- A file with an unsafe name (`__proto__`, `constructor`, `prototype`).
- A file from which Load restores nothing: every part of its content that it
  holds (settings, the saved diagram, Results, input files, edits or caches)
  would be dropped or replaced by its default. A settings-only Session whose
  `modes` is not an object, or whose settings hold nothing or were all
  dropped, is such a file, and so is a Session of version 31–41, or one of
  version 42, 44, or 47 to 50 written by the CLI or the Python API, whose saved
  settings cannot be read. A Session of version 27–30 that holds only its
  `format` and `version` loads.

Load refuses these before it asks anything or changes anything. Load does not
refuse a file it loaded before. **Save Session** still refuses what it refused
before.

Do not change a version number, resource hash, or runtime binding by hand;
changing metadata does not migrate its content.

## What a session preserves

A current session embeds its input resources, normalized settings, the last
committed render request and generated Result of each diagram mode, and
supported editor and comparison state. Replay does not depend on the original file path remaining valid.
Treat the session as sensitive when its embedded source data is sensitive.

Each diagram mode keeps its own feature label style, **Label Line**,
**Label Protection**, and **Italic gene names** (`--label_line`,
`--label_protection`, `--italic_gene_labels`). A Session saved before they
existed loads with each mode's defaults: Linear Underline and Box, Circular
None and None, and upright gene names in both.

A Linear drawing whose saved request states no legend or title side, as a
Session saved from Python does, draws its legend at the right and its title at
the bottom, in the web app as on the command line. A new Linear drawing in the
web app starts with both at the bottom and saves them.

An embedded resource may declare `checksum`, the SHA-256 digest of its bytes as
`sha256:<hex>` or as bare hex. gbdraw does not add one. The web app keeps it
when it saves the session again, and gbdraw rejects a resource whose bytes do
not match it.

Replay reads embedded BLAST outfmt 6/7 resources with the current [comparison
table rules](input-formats-and-tsv-schemas.md#comparison-and-numeric-tables).
A saved table with more than 12 columns replays from its first 12 columns. A
malformed saved table, or one whose IDs name the wrong Linear records, stops
replay with an error.

The web app and the command line write a `.gbdraw` container file (see
[The Session file](#the-session-file)); `--session_output` selects an explicit
path and implies saving. Older `.gbdraw-session.json` and
`.gbdraw-session.json.gz` files are still read.

The web app keeps one Result for each diagram mode. **Save Session** writes
every Result and the editable state: the shown mode's Result at the top level
when it has one, and the other mode's in `otherModeResult`. **Load Session**
restores saved values instead of applying fresh browser defaults, and shows the
saved mode when that mode has a Result, otherwise the mode that has one. Generate before you save when the Result should reflect changed controls.
Saving before Generate keeps the newer draft alongside the earlier Result.
Loading and regenerating keep biological identities, labels, record
placement, comparison artifacts, and supported editor state. SVG bytes or text
metrics can still differ across gbdraw versions.

A Web Session also preserves supported manual legend, plot title, and Linear
scale positions in its saved Result. After loading, **Generate Diagram** carries
each matched item's offset into the new automatic layout for the same diagram;
it does not pin an absolute page position. If the source, selected region,
record set, or layout no longer matches a moved item, Generate keeps the saved
Result and asks for that item's position reset, **Reset Layout**, or matching
settings. Preview search placement, whether the search bar is hidden, and
Layout edit hints are not saved. Keep the Session when browser positioning must
be reproduced; a raw Python render request alone does not contain those manual
positions. Session version 40 files that unreleased builds of early August 2026
saved recorded moved items only in the drawing: Load shows them where they
were, and Generate lays them out automatically.

Fresh CLI sessions, and sessions that the Python API saves, omit `config`
because they have no independent Web draft. Web initializes their settings from
`renderRequest`, including the tables it records (`-t`, `-d`,
`--feature_visibility_table`, `--label_table`, `--label_whitelist`,
`--qualifier_priority`, and `--feature_override_table`), so the next
**Generate Diagram** keeps them. Web restores the original input files from
their bindings. A Session version 40 or 41 that the CLI wrote carries a
`config` derived from its options; Web and CLI replay read it as no draft, so
these Sessions load the same way. A Web draft in `config` must contain valid
`form` and `adv` objects; a partial draft is rejected. CLI replay preserves a
supplied Web draft.

Which records Web draws from a CLI session depends on the request:

- When the request draws every record of an input file, its record source names
  that file's resource, so feature-popup record rotation works right after
  Load.
- A Linear request, or a single Circular request, can draw only some records of
  a multi-record file (for example with `--record_id` or a records table). It
  also reads that file and selects each drawn record by record ID, or by `#n`
  when another record of the file has the same ID. The file stays one File that
  draws only those records.
- A record ID that reads like a record number (`#2`, `#+2`), which only the
  Python API or a hand edit stores, names the record with that ID: Load finds
  its place in the file and gives the Linear card, the Circular Record select
  or the Circular record range that place (`#k`). When the file cannot be read,
  or no single record has that ID, Load lists it in its repair dialog and the
  text reads as that record number.
- A Record Order entry (`#1@2`) whose row is not a whole number above zero,
  written with an optional `+`, leading zeros and spaces around it, is refused
  where the CLI reads the entry: `1.0`, `0x1` and `1e0` are no rows. Only a
  hand edit stores one. Load leaves out the drawing's saved diagram, Results,
  feature list and run metadata and names the entry's place in its repair
  dialog; the drawing keeps its Web settings and the input files they name. A
  one-circle drawing, which the CLI draws without reading its entries, loads as
  saved. An older Linear request (schema 2 to 5) reads each card's row the same
  way, and is refused, as the CLI refuses it, when some cards have a row and
  some none.
- A Linear request's Record Order places each record in the row of the entry
  that names it (`#2@1` puts record 2 in row 1; an entry may also name a
  record ID), as the CLI draws it, and a row keeps the order of its entries. A
  record drawn in several windows (`--region`) keeps its windows together, in
  their order, at its entry's place in the row.
  Load refuses, as the CLI does, a Linear request whose records have a grid
  row on some records only, grid rows together with Record Order entries, or
  entries that name a record twice, a record past the records or an ID no
  record has, or another number of records; the drawing then loads as above.
  A record ID is checked against the ID Load reads from the file, also for a
  file of one record, which the CLI stores without a record ID; when Load
  cannot read such a file, each record takes the row of the entry at its place.
- A Circular Multi-Record Canvas whose records each draw one record (a record
  of a file, whole or cropped to one range) has its Record Order refused, as
  the CLI refuses it, when its entries name a record twice, a record past the
  records or an ID no record has, or leave a record out; the drawing then
  loads as above. A canvas with a record that stands for every record of its
  file is not checked at Load; the CLI checks it when it draws.
- A Linear record, or the record of a single Circular request, can be drawn
  cropped or reverse-complemented. The session then stores its crop in source
  coordinates as `region` and its orientation as `region.reverseComplement` or
  `presentation.reverseComplement`, as Web Save does. Each Linear row takes its crop and orientation from the request, so
  **Generate Diagram** draws the record the CLI drew.
- A record of a Circular batch, grid or one circle, also one that a records
  table draws among only some records of its file, reads its file and, in a
  file of several records, is selected by record ID; a crop is stored as its
  range and a whole reversed record with Reverse on. When a records table draws
  one record of a file twice (two ranges), the file's card cannot draw it
  twice, so each record of that file is stored as a copy of the record it was
  read as: a crop with its range, a whole reversed record with Reverse on.
  Every record of an older CLI session keeps its own drawn copy; rotating such
  a record needs **Generate Diagram** first.

A CLI binding uid such as `cli-seq-1` is only an initial value: each Linear
file takes the record identity of `renderRequest.records[].recordKey`. A
multi-record file, whose records are `record-1:1`, `record-1:2`, and so on,
becomes one Linear row per record with that recordKey and the request's record
selector (the `#n` of its recordKey when an older CLI session stored no
selector), so **Inherit saved comparison** finds every record it names.

A CLI comparison stays read-only in Web. **Inherit saved comparison** reuses it
after promoting an older committed request, such as a version 42 sidecar, to
the current schema. A Linear Session without a stored comparison plan loads
with **No comparison**. A CLI Session written with `-b` therefore offers
**Replace with current controls** only after a comparison is set up, and starts
no LOSAT run before that.
A saved LOSATP Pairwise comparison that holds no search results (the drawing
**Find in other files** creates, a request saved before it was rendered, or a
CLI Pairwise Session written before 0.15.0) runs through **Inherit saved
comparison**: Generate runs LOSAT in the browser, with the saved LOSATP
settings and score thresholds, for exactly the pairs of drawn records or
windows it names, or, when it names none, for the records of adjacent rows, as
the CLI searches them. Before that Generate, an edit that redraws the diagram (a
label edit, Reset record positions, Align at feature, or a record rotation) is
not drawn: a notice says that the Session has no saved comparison results and
asks for one Generate. No edit starts a LOSAT run.
**Generate Diagram** before choosing **Inherit saved comparison**, **Replace
with current controls**, or **Clear comparison** stops with
`COMPARISON_CHOICE_REQUIRED` ("Choose how to handle the saved comparison in the
Comparison panel, then Generate again."). A saved comparison whose resource is
missing reports `COMPARISON_INPUT` instead.
After **Replace with current controls**, Generate checks the comparison controls
as it does for an editable comparison, so an incomplete pair reports its
`COMPARISON_INPUT` issue. Controls that set no comparison stop with
`COMPARISON_REPLACEMENT_EMPTY` ("Set up a comparison in the Comparison panel, or
choose Clear comparison, then Generate again.").

A CLI Linear Session written without `-b` or `--losat` commits only a disabled
protein pipeline (mode `none`, no pairs). It loads with **No comparison** and
without selecting LOSATP, so Generate draws no ribbons and starts no LOSAT run.
A CLI Session written with `--losat losatp` and an editable protein pipeline
loads with the adjacent LOSATP comparison it drew. It stores the protein
results the CLI computed: Pairwise stores the comparison tables, Similarity
groups the tables and the `orthogroupResult`, and Collinear only the
`collinearityResult` (no tables). The Session loads with the LOSATP mode
that these results show, and the first Generate after Load reuses them
instead of running LOSAT again.

Without saved `ui.layoutPreferences`, the legend and plot-title positions come
from the committed `diagramOptions.output` for its mode and grouping, so a CLI
`--legend` survives loading and the first Generate.

The Web file inventory uses binding schema 2. A Session 51 Circular drawing
holds its input as File cards, `webFiles.bindings.circularSources` (each card
`{uid, gb, gff, fasta}`, every file a binding or null). The Circular record
selections (`recordsOff`, the Record select and the record positions) name a
record by its card's uid, or `<uid>:<k>` for the `k`-th record of a file of
several. A Session 51 does not write `c_gb`, `c_gff`, `c_fasta` or a composite.
A Session 41 to 50 may hold an explicit composite `c_gb` (ordered component
resource bindings, each with its own filename, MIME type, modification time and
exact bytes; duplicate payloads can share storage while every occurrence is
kept). Loading it makes one File card per component, in order, with uid
`record-<n>` (`source-<n>` when the request drew the files as one source), and
maps a `#N` record selector (`#02` and `#+2` are `#2`) to that record where the record counts are known;
otherwise the selector stays `#N`, and the Web app places it over the records of
the cards as they were loaded, taken together in card order. Python validates and preserves a draft binding of a
Session 41 to 50 without combining its components for rendering.

A Session 51 Linear drawing names the File card of each row: a row of
`webFiles.bindings.linearSeqs` may hold `fileUid`, the uid of its card. Two
cards whose files have the same bytes share one stored resource, and the key
keeps them two File cards when the Session is loaded. A row without it, as in
a Session written before the key existed, belongs to the File of every row
that names the same resource.

A Session 51 Circular drawing binds each similarity ring's comparison genome as
a list of files (`c_conservation_fastas` and `c_conservation_sequence_sources`,
one list per ring, in the ring's file order), and its
`conservationLosatFastaSources` and `conservationSequenceSources` hold one list
of resource IDs per ring. A Session 50 or older wrote one file or none per
ring; it loads as a ring of that one file, or a ring without files.

Schema-1 ordinary bindings and File arrays remain supported. Existing sessions
without explicit bindings keep their request-derived source initialization;
original components cannot be recovered if their membership was never saved.
Schema 2 is accepted with sessions 41–42, 44, and 46–51. Python refuses unknown or malformed
bindings; the Web app drops each one and lists it in the **Load this file?** dialog
before the import replaces the current work. Older schema-1 readers reject new
schema-2 documents; changing the schema number does not convert them.

## Linear wrap length

A [wrap length](command-line.md#wrap-one-record-over-several-rows) is stored as
`canvas.linear.wrap_length` in the request's config. `--session` and
`session_to_request()` draw the same rows. A row has no identity in a Session:
the file holds the one record and the length. The file also holds the layout and
scale style the figure drew with, so a Session of a figure with nothing to cut
holds the same leaves as one without the option, besides the length.

The Web app shows the length in **Wrap Rows** (see [Wrap Rows](web-app.md#wrap-rows)).
Load reads it into that field from the form key or the config leaf, including a
Session written by `--save_session`, by the Python API, or by the Web app of
gbdraw 0.14.5, which kept the length under the settings that are not editable in
the Web UI. A length stored in another form that Python accepts, such as `"5kb"`
or `"Auto"`, reads as Python reads it; a value Python refuses is dropped, with a
row in the Load dialog. **Save Session** writes the field's value, in bp or
`"auto"`, as the form key and the config leaf.
When a record is cut, Generate stops with an error and keeps the last Result if
the request holds a setting that rows cannot draw.

A Session that holds both a wrap length and a record position with an x other
than 0 (`layout.recordTranslations`; for example one written by the Python API)
for a record the length cuts is no longer drawn: `--session`,
`session_to_request()` with `render_request()`, and Generate in the Web refuse
it and say to set the position to 0 or not to wrap. gbdraw 0.14.5 drew every row
of that record shifted by the one x. Loading the Session in the Web still shows
the figure it saved.

## Fonts

A Session and a render request store the font by name (the CSS font-family
list, `objects.text.font_family`), never the font file. The Session's preview
never embeds a font; only exported SVG does (see
[Fonts](output-formats-and-export.md#fonts)). For a custom font, the web app
notes this under **Font** and in the **Save Session** notice, and
`--save_session` logs it.

A Session that stores only the full resolved configuration, as the command
line writes it, stores its font list in `objects.text.font_family`. When that
is the packaged list, the web app loads it as the default **Font** (`null`),
so **Save Session** then writes no font override; any other list loads as the
chosen **Font**.

When the first family of a Session's font list is not available, the command
line and Python log a warning and draw the nearest font: the first available
family of the list, else the Liberation face of its generic kind (serif,
sans-serif, or monospace). A later family that is not available changes
nothing, because it is not drawn. Give
the font with `--font_file` to use it. The web app asks before it loads such a
Session, without starting the drawing Worker: **Load font file…**, **Use
installed font…** (Chrome and Edge), **Load with** the nearest font, or
**Cancel**. **Load with** keeps the requested name in **Font**, shown as not
available, draws with the nearest font, and saves the original name again.

## Linear file-level defaults

A Linear source card carries a default **Organism / strain** and **Subtitle /
title** that apply to every record read from that file. A record that leaves its
own field empty inherits the file default; a record that fills it overrides.

`renderRequest.records[].presentation` always carries the resolved text that is
drawn. `webFiles.linearRecordMetadata[]` records the inheritance separately, so
loading restores the same editable state:

| Field | Meaning |
|---|---|
| `fileDefinition`, `fileSubtitle` | the source card's file-level defaults |
| `recordDefinition`, `recordSubtitle` | the record's own value, empty when it inherits |

Both pairs are written only when the source has a file-level default. Sessions
written before these fields existed carry neither; those readers compare the
resolved text against the file default instead, which reads an override that
happens to repeat the default as inheritance. Request schema 8 adds no field for
these Web-only defaults,
because these fields describe Web editing state rather than the
render request: a reader that ignores them still renders identical output.

`webFiles.bindings.linearSeqs[].inferred_definition` stores the definition
inferred from the record that row selects. It is written when a GenBank File is
uploaded or a row selects another record, and a record's definition is its own
value, then the file default, then this value. Sessions saved before the field
existed, and Sessions written by the CLI, carry none and are not re-inferred when
loaded, so their records keep the definitions they were drawn with.

`modes.<mode>.config.recordsOff` lists the records the Web app does not draw:
a Linear card uid, or a Circular source selector such as `#3`. Omission or `[]`
means every record is drawn. The Web app writes it only when a record is off, and Session version
46 is unchanged. The settings of an off record stay in the Session. The render
request holds only the records that are drawn, so it has no new field. A CLI
`--session` replay draws only those records, and a CLI re-save keeps
`recordsOff` and the settings of the off records.

Session 44 replaces the two editable Linear visibility booleans with independent
selected modes: `linear_accession_visibility` and `linear_length_visibility`,
each set to `auto`, `show`, or `hide`. Auto resolves from the effective rendered
rows and is projected to the existing request-schema-7 booleans; the request and
Python render model did not gain a new field. A version-42 `true` becomes Show,
`false` becomes Hide, and a missing boolean becomes historical Show. If a
selected-mode field is already present, it takes precedence. Current writers do
not write the retired booleans.

In a Session 27–44, the plot-title text (`plot_title`), plot-title font size
(`plot_title_font_size`), the record-label default font size (`def_font_size`),
and the comparison thresholds of the mode that was not shown are in
`config.modeProfiles`; the shown mode's values are the flat `form` and `adv`
fields. Load gives each mode its own values. When a Session has no per-mode
entry, its saved flat value belongs to the shown mode only, and the other mode
starts with its defaults. A missing `config.linearRecordLayout` means **Arrange in
rows** is on. A missing `ui.linearTypographyLinked` means the scale and ruler
label font sizes are linked while they are equal. A Circular request supplies no
Linear display values, so a Session without a saved draft keeps Accession and
Length at Auto and Replicon off.

When several records share a Linear row, a label or subtitle that no record of
the row contradicts describes the whole row and is drawn once beside it. An
empty value does not contradict anything, so a records table may name a row on
its leading record alone. A value that differs from the one the leading record
carries is record-local, and every record of the row then draws that line above
itself, including the record that leads the row. A subtitle follows its label,
so it is never left beside the row on its own.

Older Linear sessions may contain automatically inferred replicon or organelle
names saved as subtitles. These values remain visible when the **Replicon** row's **Show** box is
off: loading does not guess their origin or remove matching text. Clear an
unwanted record subtitle to restore its file default; clear that default too if
no subtitle is wanted. New uploads leave automatic names to the **Replicon** **Show** box.
Loading preserves the saved preview. **Generate** applies the current settings
and definition alignment, so its placement can differ from an older preview.

## Saving settings before loading a source

**Save Session** also works before any biological source is loaded. It preserves
the full editable configuration, Circular and Linear mode profiles, supported
editor preferences, and auxiliary files such as colors, filters and qualifier
priorities. **Load Session** replaces the current Session with those settings,
clearing any previous sources and Result. A rejected Load restores the previous
work. Load a real source and Generate to apply the saved settings to a diagram.

This settings-only variant was introduced in session 42 with explicit
`renderRequest: null`,
empty `results`, and a null feature catalog. It has no committed render. Missing
requests, dangling resources, or biological inputs in either mode cannot select
this variant. Auxiliary files retain their ordinary resource bindings and bytes.

Python can load and materialize a settings-only Session. CLI replay,
`session_to_request()` and `render_session()` report that it has no biological
render request. Existing supported full Sessions remain readable. Current
writers emit a session 51 whose drawing holds no request, while current readers
also accept the session-42, session-44, and session-46 to session-50
settings-only forms. Readers whose maximum version is 42, 44, or 46 to 50
reject newly written session-51 files.

Older settings JSON without a `format` field (containing `form` or `adv`) still
uses the legacy configuration import. It does not need a render request. This
is distinct from a malformed `format: "gbdraw-session", version: 41` envelope.

## Replay boundaries

On the command line, `gbdraw render --session FILE` replays every drawing that
has a Result (the top-level set and `otherModeResult`), or the drawings named
with `--drawing`. The `circular` and `linear` subcommands replay their own
mode's drawing and fail when the Session has no Result of that mode. Output
prefix, format, session-output, and overwrite options may replace their saved
counterparts. Other diagram options are rejected because they would combine
persisted and new settings ambiguously. The [command-line
reference](command-line.md#sessions-and-output) gives the output names.

When you replay a Session 31 or later with `--save_session` or
`--session_output`, the CLI first brings the Session to the current version and
validates it, so a Session that cannot be written again renders nothing. It
then replaces each rendered drawing's Result set where it is, at the top level
or in `otherModeResult`, keeps the other mode's set and the saved `ui.mode`,
and preserves the editable draft's component bytes, order and File metadata.
The re-save also replaces what both sets share: `losatCache` holds the entries
the new render returns, `losatDerivedCache` keeps the Session's own entries
unchanged (a CLI render builds none, and a Session saved by a fresh CLI render
has an empty derived cache), and `proteinIdentityManifest` and `legacyArtifacts`
come from the new render (with both drawings, `legacyArtifacts` come from the
Linear one). A Circular render, one diagram or a batch, returns
the Session's own `proteinIdentityManifest` and `legacyArtifacts`, so the
protein entries that the re-save keeps still resolve. A Linear LOSATP render
tries only the pending legacy protein entries of the record pairs it
compares; an entry it cannot match stays pending, with a warning, so a later
Web Generate can still use it. Legacy derived evidence is dropped once the
Session has current derived entries, or when the render used the last pending
entry. If
the render migrates older protein IDs (only Sessions 44 and older have them),
gbdraw rewrites the protein references throughout the Session. A resource
whose bytes are unchanged
keeps its ID and file name; a resource whose bytes changed is stored under a new
ID, and resources that nothing names any more are dropped. Explicit Web
bindings, including null and empty lists, take precedence over historical
direct-source lists.

In Python, `render_session()` is the persisted-session entry point.
`load_session_document()` validates a document, and `materialize_session()`
exposes embedded resources only while its context is active.
`session_to_request()` converts a current materialized session to a typed
request. Rendering that request alone does not replay saved comparison
artifacts; use `render_session()` when those artifacts belong in the result.

`render_request()` accepts current typed requests, not historical session
envelopes. Public typed session conversion accepts full versions 31–33, 39–42, 44, and 46–51;
versions 27–30 have no `renderRequest`: the CLI replays them, and the Web app
loads them from their saved settings. A Linear replay that combines `--region`,
`--reverse_complement 1`, and `-b` or `--comparisons_table` now crops before it
reverse-complements, so it can draw another window than the one its stored
comparison was searched on; it prints a `WARNING:` line, and the comparison may
need to be run again. Request schema 9 keeps schema 7's
display values and schema 6's input cardinality, including selectorless `all`
inputs. Resolve a typed request
before encoding when it still contains deferred paths or collection-level transforms.
[Automatic Linear
orientation](comparison-programs-thresholds-and-results.md#automatic-linear-orientation)
and a [feature anchor](command-line.md#record-selection-and-layout) are
planner-only options: a Session stores their results, not the options.
`resolve_request()`, and every Session writer, writes the Reverse complement
flag of each record the orientation rule reversed, and draws an anchor request
once to write the display start of each record it rotated into
`renderRequest.records[].display.startCoordinate` and each record's translation
into `renderRequest.layout.recordTranslations`, replacing the starts and
translations it held. A Session saved by 0.14.5 from an anchored figure stores
sideways translations of its circular records; it draws as it was saved, and
the anchor rotates them only when it is applied again.
A Session saved with `--auto_orient` or `--anchor_feature` therefore draws the
same figure when it is loaded, without the options. A typed Linear request that
still sets `auto_orient=True` or `anchor_feature` is not encoded
(`CanonicalRequestEncodingError`; resolve it first), and a canonical request
with `autoOrient` or `anchorFeature` is rejected as an unknown field.

## Similarity alignment in requests and Sessions

For Linear requests, `renderRequest` schemas 8 and 9 store `recordTranslations`
and `similarityAlignment` inside `renderRequest.layout`. The nested alignment
plan is schema 2; this does not change the Session version or request schema.
Every translation has one stable `recordKey` and finite `x` and `y` values. An
active plan covers those displayed keys. It stores the exact reference and each
target's Select or Skip outcome and rationale. The record's presentation or
region setting decides the orientation used to project each anchor center.
Current readers reject partial, malformed, mismatched, or unsupported plans.
Schema 1 of the nested plan was never released and has no reader. There is no
Circular form or generic transform matrix. A Python
`SimilarityAlignmentReference` is not saved: writers store the plan it resolves
to.

Web **Align…** and **Review alignment options…** read the direct ortholog links
for the selected Similarity Group from the orthogroup result in the committed
`renderRequest`, not from the feature catalog. A link counts only when both
ends bind to current members of their own source records. Missing or unbound
links leave the usual Review rules in place instead of a guess. A Web LOSATP
Generate commits its typed orthogroup or Collinear result with the request, so
Align, record rotation, and Save and Load use the same links without running
LOSATP again. A Web Session 31 to 44 could store its LOSATP comparison as the
search itself, with the raw rows it found in `losatCache`. Web Load gives such
a request the results of those rows, as a Generate commits them, so a redraw
before the first Generate (a label edit, Reset record positions, Align) needs
no LOSAT run. When the saved rows do not answer every search,
the request keeps the search, and Generate runs it in the browser; until then,
a redraw stops with the same notice. Web Load
does the same for a Session 46 or 47 that `gbdraw linear --losat losatp
--session_output` wrote between 2026-10-11 and 2026-10-23, before the CLI
stored the results itself. If such a file's saved rows cannot be read, it
loads with its search, and the Load dialog says so.

Released request schemas 1, 2, 5, 6, and 7 remain readable. Their
`alignOrthogroupFeature` protein-setting string is read only when loading old
files. Current writers emit neither that field nor the old Session-only
`orthogroupState.selectedOrthogroupAlignmentFeature` copy. A released older
Session with saved feature-catalog and orthogroup identity metadata is
converted to the current schema-2 plan before saving. Malformed or unmappable
old values produce an actionable error without replacing the last successful
Result. Current requests reject group-only input. Loading a saved preview does
not start LOSATP; [Save and Load Sessions](web-app.md#save-and-load-sessions)
describes when Load starts the diagram engine.

A current Session round trip keeps exact feature and record identities,
Select/Skip rationale, record orientation, base translations, and the data
that **Reset alignment…** needs: the immediate pre-align positions and the
directions that Align changed. Ordinary Generate renders the saved plan without
guessing a new anchor. A stable reorder resolves by `recordKey` and biological
feature identity. Source replacement, crop, selector, and record drag clear the
plan with a visible reason. Manual Reverse keeps the plan and aligns the same
anchors on the next Generate.

**Reset alignment…** offers positions only (keeping current directions) or
positions plus the latest Align's actual direction changes. Combined Reset
restores the absolute pre-Align directions only for those records, including a
changed reference, and replaces later manual direction edits on those targets.
Either scope clears the plan and the saved Reset data; Undo restores them
before you can choose another scope. See
[Web Reset](web-app.md#reset-positions-or-directions).

A stale reference requires Reselect/Clear, and a stale target requires
Select/Skip. While a repair is pending or has failed, the last successful
Result stays. Undo/Redo restores the whole alignment. Preview-only guides,
candidate markers, and recommendation badges are never saved.

The Reset data is stored in `editorState.alignmentResetReceipt`, separately
from the direction-independent plan. It binds source bytes, record/selector/crop
identity and exact anchors. It stores only actual absolute direction deltas
plus any reference x correction, and never a review mode or Custom policy. Save
and fresh Load keep it. Style regeneration, stable reorder and ordinary Reverse
do not rewrite the pre-Align directions. Source/selector/crop invalidation and
record drag clear it with the plan.

An older Session without saved direction data keeps its position baseline,
and combined Reset is disabled. When the saved Reset data has an empty
direction list, the dialog instead says that the latest Align changed no
directions. Malformed or stale Reset data is rejected before it replaces the
current alignment; it is not silently dropped. The Reset data needs no format
change of its own: the plan stays schema 2.

In Web **Run Info**, **Source recipe** uses the original input filenames and
public CLI settings. Keep those original files and download any listed
generated helpers with **Download reproducibility files**. That bundle also
includes the session that **Exact replay** refers to, with its embedded
resources and saved analysis results. The Web Run Info tab shows nothing for a
Source recipe that cannot express the committed settings losslessly.

Both commands target the successful generation represented by Run Info, even
after Undo/Redo or edits to the current controls. Exact replay reconstructs that
committed generation; it does not apply later preview-only editor changes or an
ungenerated draft. **Save Session** is the route for preserving editable work
alongside the earlier Result. Exact replay does not promise byte-identical SVG
across gbdraw versions or font environments.

## Saved comparison results and cache reuse

Sessions can retain raw comparison rows, derived Similarity groups or
Collinear blocks, and the protein identity information needed to bind them to
features. Every derived runtime handle must resolve to the identity information
stored with that artifact. A missing or inconsistent identity fails instead of
falling back to a display label.

Comparison cache reuse requires the same sequence content, selected proteins,
record and feature bindings, query/subject direction, program, and meaningful
search arguments. Filenames and display labels do not define cache identity.
Only affected record pairs rerun when one valid cache key changes. A Session
stores each raw result once: rows that share a cache key, such as two ring
files with one sequence, share one entry named by the first row.
A LOSATN or TLOSATX search whose records are not each the whole of its genome
(a crop, a window, a file of several records, or files linked through a shared
row) carries its genome pair's search space (`--searchsp`) in its cache
arguments. A result saved before gbdraw counted E-values per genome has no
such argument, so it is not reused for that search: Generate searches again
and the E-values follow the genome pair. A whole one-record pair keeps its key
and its saved result. A LOSATP search carries its subject genome's protein
letters (`--dbsize`) in its cache arguments under the same rule, so a LOSATP
result saved for a crop, a window, a multi-record file, or a multi-file row is
searched again too. A Circular similarity ring's LOSATN or TLOSATX search
carries the search space of the reference genome and the ring's genome in its
cache arguments under the same rule (unless both are one file of one record),
so a ring result saved before is searched again at the next Generate.

A TLOSATX genetic code (a record's, a ring's, or the Reference's) must be one
of the NCBI tables LOSAT reads: 1–6, 9–16, 21–31, or 33. gbdraw 0.14.5 and
older stored any positive integer. Every entry that starts a search refuses
another code before the search, naming the field: the command-line options
and records or conservation tables, the Python API, the CLI replay of a
Session 27–30 (which has no `renderRequest`) by `gbdraw render --session`,
`gbdraw circular --session`, or `gbdraw linear --session`, which runs the
searches of its recorded command or of a Circular Web Session's rings again,
and Web Generate, before it reuses a saved result. A Linear Web Session 27–30
starts no LOSATN or TLOSATX search in that replay, so it is not refused. The
Web app loads such a Session. A `renderRequest` holds no TLOSATX code, so on a
Session 31 or later `gbdraw render --session`, `gbdraw circular --session`,
`gbdraw linear --session`, and `render_session()` run no search and draw the
saved rows. Change the code and run the comparison again.

Pairwise hit limits, Similarity-group member limits, and Collinear block
settings are derived options. Changing one recomputes the affected derived
result while retaining eligible raw search rows. Current derived artifacts
record their upstream raw keys and requested settings. Collinear results
also record the effective `cds` or `locus` unit kinds produced by `auto` and
whether orthogroup inference was enabled. Sessions preserve each LOSATP mode's
hit-limit drafts. A saved Collinear pipeline without `collinearInferOrthogroups`
uses its historical inference behavior (ON); new state defaults to OFF on the
Web, the CLI and the Python API.
Collinear block parameters stored as `null` (written by the Python API of
0.14.5 and earlier for unset parameters) read as their defaults in Python and
in the Web; current writers store the defaults themselves.
A Session without saved Web controls, such as one the CLI or the Python API
writes, opens with its LOSATP comparison in the Comparison controls; the pairs
a Pairwise comparison lists become its Selected pairs.
In the Web, any derived result read from a Session loads unchanged and is
recomputed once from the raw search rows when the analysis runs again.
A Linear drawing that the Web app saved in a Session version 51 also keeps
which stored LOSATP results its next Generate reuses
(`webFiles.bindings.linearCanonicalComparisons`): the results its last
Generate drew, or none after **Clear LOSAT results**, so a cleared drawing
searches again after the Session is loaded. Each entry names a stored result
of that drawing's request; any other entry makes Python refuse the file, and
the Web app's Load leaves it out and lists it in the **Load this file?**
dialog. A Session the CLI wrote, or the Python API wrote from a request
(`build_session_document`, `replace_drawing_request`), and a Session saved before,
has no such list: its drawings reuse the results their request stores. Saving a
built Session document again as it is keeps the list.
The Web, the CLI, and the Python API compute the cache key of a derived result
the same way, from every option that changes the result.

**Save Raw LOSAT TSV** resolves generated protein handles to stable readable
aliases. Uploaded comparison TSV is never rewritten. Export raw results to keep
a lasting record; the cache exists to avoid repeated work.

Release notes record when support changed;
this page documents current support.

## Retired inputs

New commands and Python calls reject the names and values below. A Session or
a canonical request schema 1–2 saved by an earlier release may still use them:
the CLI and the Python API rewrite them before they draw. The Web app reads
those a Session 31–33 request stores the same way, except a Circular slot
`spacing` (see below the table). A retired CLI flag exits with status 2 and
names its replacement. A retired Python field raises `TypeError`; there is
no alias. Field names stored inside a Session file do not change.

| Retired input | Current input |
|---|---|
| Circular `--multi_record_size_mode sqrt` | `--multi_record_size_mode auto` |
| Linear `--label_placement on_feature` | `--label_placement above_feature` |
| Linear `--track_layout spreadout` / `tuckin` | `--track_layout above` / `below` |
| `--depth_tick_interval` | `--depth_large_tick_interval` |
| `--feature_table` | `--feature_visibility_table` |
| `--collinear_max_gene_gap` | `--collinear_max_unit_gap` |
| Circular slot `spacing` | `inner_gap_px` and `outer_gap_px` |
| Circular slot `strict`, `compress`, or `reserve` | No direct replacement; geometry and reservation are derived from `side` |
| Linear `--protein_blastp_mode pairwise` / `orthogroup` / `collinear` | `--losat losatp --losatp_mode pairwise` / `similarity_groups` / `collinear` |
| Linear `--protein_blastp_mode none` | Omit it; without `--losat` no protein comparison runs |
| Linear `--losatp_bin` (`--losatp-bin`) | `--losat_bin` |
| Linear `--ncbi_blastp_bin` (`--ncbi-blastp-bin`) | `--ncbi_blast_bin` |
| Linear `--losatp_threads` (`--losatp-threads`) | `--losat_threads` |
| Linear `--protein_blastp_max_hits` | `--losatp_max_hits` |
| Linear `--protein_blastp_candidate_limit` | `--losatp_max_target_seqs` |
| Linear `--align_orthogroup_feature` | `--similarity_alignment_feature` |
| Linear `--protein_blastp_output FILE` | `--losat_output_dir DIR`, which writes `DIR/losatp.raw.tsv` |
| `LinearComparisonOptions(protein_mode=...)` | `losat="losatp"` with `losatp_mode="similarity_groups"` / `"collinear"` / `"pairwise"`; `"none"` becomes `losat=None` |
| `LinearComparisonOptions(blastp_executable=...)` | `ncbi_blast_executable` |
| `LinearComparisonOptions(candidate_limit=...)` | `max_target_seqs` |
| `LinearComparisonOptions(orthogroup_member_max_hits=...)` | `member_max_hits` |
| `LinearComparisonOptions(losat_executable="losat")` | `losat_executable=None` (the new default) |
| `LinearDiagramOptions(protein_blastp_mode=...)` | `losat_search=LosatSearchOptions(program="losatp", losatp_mode=...)`; `"orthogroup"` becomes `"similarity_groups"` |
| `LinearDiagramOptions(protein_comparison_pairs=...)` | `LosatSearchOptions(pairs=...)` |
| `LinearDiagramOptions(losatp_bin=...)` / `ncbi_blastp_bin` / `losatp_threads` | `LosatSearchOptions(runtime=LosatRuntimeOptions(losat_executable=..., ncbi_blast_executable=..., threads=...))` |
| `LinearDiagramOptions(protein_blastp_max_hits=...)` | `LosatSearchOptions(losatp_max_hits=...)` |
| `LinearDiagramOptions(protein_blastp_candidate_limit=...)` | `LosatSearchOptions(losatp_max_target_seqs=...)` |
| `LinearDiagramOptions(orthogroup_member_max_hits=...)` | `LosatSearchOptions(losatp_member_max_hits=...)` |
| Circular `--conservation_fasta` | `--conservation_sequence` (FASTA, GenBank, or DDBJ); recorded invocations are rewritten |
| Circular `--conservation_table` column `comparison_fasta` | `comparison_sequence`; Sessions store the resolved table, so they need no rewrite |
| `CircularDiagramOptions(conservation_fasta_files=...)` | `conservation_sequence_files`; the Session field stays `conservationFastaFiles` |

The config value `labels.stroke_width` (the leader line width) is removed:
leaders and underlines are 0.07 em of the label font size wide, at least 1 px.
A `config_overrides` entry or `--config_override` for it fails with the
unknown-path error. A Session or stored config that still holds it loads, and
its diagram draws the new width.

Long options of more than one word use underscores, with two aliases that still
work: `--annotation-table` for `--annotation_table`, and
`--gc_content_tick_interval` for `--gc_content_large_tick_interval`.

In the CLI and the Python API, a Circular slot whose spacing an earlier release
stored as a factor still draws. Set explicit pixel gaps (`inner_gap_px`,
`outer_gap_px`) before you save it in the current format; a factor cannot be
saved without loss. The Web app drops a factor spacing of a Session 31–33 at
Load and reads a spacing without a unit as pixels; it lists both in
**Load this file?**.

## Record rotation and feature placement

Session 41 and request schema 7 add requested record display and feature placement
intent together. Schema 6 keeps its original cardinality and row-inheritance
meaning; session 40 keeps its committed request and editable config as the sources of replay and draft.

Each schema-7 record has `display: {isCircular, startCoordinate}`. Both values
are nullable. A null start and an explicit source coordinate 1 remain distinct.
`diagramOptions.featurePlacements` contains sorted exact record/biological-feature
identities with a Main or mode-compatible lane-1 target. Auto removes an override.
The tolerance is `canvas.feature_overlap_tolerance_bp`, a non-negative integer
with default 0. Resolved lanes, pixel coordinates and display fragments are not
requested persistence fields.

Supported older requests have unset display, empty placements and tolerance 0.
Saving a schema-5/6 Web session promotes it without requiring Generate. Versions
27–30 still load without a `renderRequest` (CLI replay and Web Load), and
unknown or development-only versions remain rejected.

Editable Web rotation and placement drafts are saved in config, separately from
the last successful request and Result. An inactive rotation start stays in the
draft but is omitted from the effective request. Load restores both states;
Generate applies the draft. Source replacement invalidates the replaced source's
bindings, even when its filename or input-card UID is unchanged.

## Session and request structure

The [JSON Schema files](schemas/README.md) (draft 2020-12) describe a stored
Session of any supported version and a canonical `renderRequest` of the current
schema; their page also has diagrams of both formats. The command line and the
Python API refuse a Session outside its schema. They refuse a current-schema
request outside its schema too, except a retired `collinearityAnchorMode`, which
they read as `rbh` with a warning (see the removed Collinear values above). They
also check values, references, and rules across fields that the schemas do not
state, so a file inside them can still be refused. A request of an older schema
is converted, not described.

`tools/generate_web_contracts.py` writes the schemas and their page from
`gbdraw/session_contract.py` and `gbdraw/session_request_codec.py`; do not edit
them by hand.
